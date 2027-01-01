# [Fitting Gaia DR4 Epoch Astrometry](@id fit-dr4)

Gaia Data Release 4 (December 2026) publishes **epoch astrometry**: every individual
along-scan position measurement behind the catalogue's parallaxes and proper motions. With
it, an orbit can be fitted to Gaia's own measurements instead of to summary numbers.

This tutorial downloads the data of one star, reduces it, and fits an orbit. The star is
**Gaia-4**, whose companion of about 11.8 M<sub>jup</sub> has a 571 day orbit
([Stefansson et al. 2025](https://doi.org/10.3847/1538-3881/ada9e1)).

!!! note "Credit"
    If you use Gaia data in a publication, please follow
    [ESA's citation instructions](https://www.cosmos.esa.int/web/gaia-users/credits).
    The data license is [here](https://www.cosmos.esa.int/web/gaia-users/license).

```@example 1
using Octofitter
using Distributions
using CairoMakie, PairPlots
using CSV, DataFrames
using Statistics
using Pigeons
```

## [Getting the data](@id dr4-download)

Epoch astrometry is not a table you can query with ADQL. The Gaia archive serves it per
source through its DataLink service, as the product `EPOCH_ASTROMETRY`. All you need is the
star's DR4 `source_id`:

```@example 1
const GAIA4_SOURCE_ID = 1457486023639239296

dr4_epoch_astrometry_url(source_id) =
    "https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY" *
    "&ID=$source_id&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=csv"
nothing # hide
```
```julia
using Downloads
file = Downloads.download(dr4_epoch_astrometry_url(GAIA4_SOURCE_ID), "gaia4.csv")
```

```@example 1
# This page is built from a copy of the file that call returned on 2026-12-31. # hide
file = joinpath(@__DIR__, "data", "gaia_dr4_epoch_astrometry_$GAIA4_SOURCE_ID.csv.gz") # hide
nothing # hide
```

A few things to know about the service:

* **Source identifiers.** Use the DR4 `source_id`. A star's identifier can change between
  releases; the table `gaiadr4.dr3_neighbourhood` maps DR3 sources to DR4 ones.
* **Which sources have it.** `has_epoch_astrometry` in the table `gaiadr4.all_source_flags`
  says so. A source without it gives an empty file rather than an error.
* **Several sources at once.** `ID` takes a comma-separated list, and the rows come back in
  one table. The archive allows 50 sources per request to anonymous users and 5000 to
  registered ones. Split the table by `source_id` afterwards.
* **From Python**, the same product is
  `Gaia.load_data(ids=[…], data_release='Gaia DR4', retrieval_type='EPOCH_ASTROMETRY',
  data_structure='DATAMODEL_GAIA', format='csv')` in `astroquery`.
* **Special cases.** The very brightest stars and crowded fields have products of their own,
  `EPOCH_ASTROMETRY_BRIGHT` and `EPOCH_ASTROMETRY_CROWDED_FIELD`. This page does not cover them.

ESA describes the [service](https://www.cosmos.esa.int/web/gaia-users/archive/datalink-products),
[every column](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html),
and the release's [known issues](https://www.cosmos.esa.int/web/gaia/dr4-known-issues).

The table has one row per **transit** of the star across Gaia's focal plane. During a transit
up to ten CCDs measure the star: the sky mapper (SM), then AF1 to AF9. The per-CCD columns
therefore hold ten values in each row, which the CSV file writes as text, `(v1, v2, …)`. This
function reads the file and turns that text into vectors:

```@example 1
function read_dr4_epoch_astrometry(file)
    parsevalue(s) = s == "true" ? true : s == "false" ? false :
                    s in ("", "null") ? missing :
                    something(tryparse(Int64, s), tryparse(Float64, s))
    parsearray(s) = parsevalue.(split(strip(s, ['(', ')']), ", "))
    isarray(s) = !ismissing(s) && startswith(s, "(")
    ccd = CSV.read(file, DataFrame; stringtype=String)
    for col in names(ccd, Union{Missing,AbstractString})
        any(isarray, ccd[!, col]) && (ccd[!, col] = passmissing(parsearray).(ccd[!, col]))
    end
    return ccd
end

ccd = read_dr4_epoch_astrometry(file)
ccd[1:3, [:transit_id, :ra0, :dec0, :obs_time_tcb, :scan_pos_angle, :centroid_pos_al, :used_by_agis_al]]
```

!!! warning "Keep the times as integers"
    `obs_time_tcb` counts **nanoseconds** since J2010.0 (JD 2455197.5, TCB) and must stay an
    `Int64`. If your own reader turns it into a floating-point number,
    `reduce_dr4_transits` takes it for a Julian date.

The columns this tutorial uses are:

| Column | Units | Meaning |
|---|---|---|
| `source_id`, `transit_id` | none | The star, and one crossing of the focal plane |
| `ra0`, `dec0` | deg | The tangent point that positions are counted from; the same for all rows of a source |
| `obs_time_tcb` | ns | Time of each CCD observation at Gaia, since J2010.0 (TCB) |
| `obs_time_bary_corr` | ns | Correction of that time to the solar-system barycentre |
| `scan_pos_angle` | deg | Position angle ψ of the scan |
| `centroid_pos_al` | mas | Along-scan position of the image |
| `centroid_pos_error_al` | mas | Its uncertainty |
| `parallax_factor_al` | none | Along-scan parallax factor, one per transit |
| `used_by_agis_al` | bool | Whether Gaia's own astrometric solution used this observation |
| `sub_pixel_coord` | pix | Where within a pixel the image fell, along scan |
| `g_mag` | mag | G magnitude |

`scan_pos_angle` is in **degrees**, and `GaiaDR4AstromObs` takes degrees, so there is nothing
to convert.

## [From CCD observations to transits](@id dr4-reduction)

The CCD observations of one transit are taken seconds apart. For an orbit they carry the same
information, but they are *not* independent: they share the error of the spacecraft's
attitude. We therefore collapse each transit into a single measurement, with
[`reduce_dr4_transits`](@ref):

```@example 1
transits = reduce_dr4_transits(ccd)

(; transits_in_file = nrow(ccd),
   transits_used    = length(transits),
   first_epoch_mjd  = minimum(transits.epoch),
   last_epoch_mjd   = maximum(transits.epoch),
   baseline_yr      = (maximum(transits.epoch) - minimum(transits.epoch)) / 365.25)
```

It takes the table of one source, and does three things:

* **It keeps the CCD observations that Gaia's own solution used** (`used_by_agis_al`), which is
  Gaia's outlier rejection. Transits with none left are dropped.
* **It takes the location of a Student-t distribution** (three degrees of freedom) through
  each transit's centroids. The centroids are heavy-tailed, so a plain mean will not do.
  The Student-t location is as robust as a median to the one or two CCDs that go
  bad in a transit, and about 10% less noisy. Its scale combines the formal per-CCD errors
  with one extra scatter for the star, fitted to all its transits together.
* **It fits and removes a sub-pixel sinusoid.** Bright stars keep an error that repeats
  with the position of the image centre within a pixel. For saturated stars, G ≲ 6, its
  amplitude is typically 0.2–0.5 mas in every CCD centroid, larger than the signal of
  most planets. `reduce_dr4_transits` fits one sine and one cosine in each of Gaia's two
  fields of view. It uses only the differences between the CCDs of a transit. A companion
  moves all of those together, so this fit cannot absorb an orbit.

There is no magnitude threshold: every star gets the same treatment, and for a faint one the
fitted amplitude comes out near zero. Gaia-4 has G = 11.9:

```@example 1
unique((; r.fov, amplitude_mas = hypot(r.subpixel_sin_ref, r.subpixel_cos_ref)) for r in transits)
```

!!! note "What this reduction does and does not model"
    The error bars describe the scatter of the CCD observations *within* a transit. They
    cannot include what all the CCDs of a transit share, such as the attitude error, so
    keep the `astrometric_jitter` parameter below. Before publishing, check that your
    conclusions do not depend on the reduction, for instance with
    `reduce_dr4_transits(ccd; nu=10)`, or with `subpixel=false` for a faint star.

### [Two calibration terms in the fit](@id dr4-calibration)

Given a table from `reduce_dr4_transits`, [`GaiaDR4AstromObs`](@ref) includes two
calibration terms in the model by default:

| Term | Variables | What it is |
|---|---|---|
| Field-of-view offsets (`fov_offsets`) | `fov_common_mas`, `fov_diff_mas` | A constant along-scan offset in each of Gaia's two fields of view, as their mean and their difference (following − preceding). It depends on magnitude and colour, and is largest for bright stars. |
| Sub-pixel sinusoid (`subpixel`) | `subpixel_sin_fov1`, `subpixel_cos_fov1`, `subpixel_sin_fov2`, `subpixel_cos_fov2` | The coefficients fitted above. Sampling them carries their uncertainty into your orbit instead of trusting the fitted values. |

If you leave out the observation's `variables`, these six and an `astrometric_jitter` are
added for you. **If you write the block yourself, it replaces the default one**, and you
add the lines by hand, as we do below. Leaving them out is an error that
prints the lines to paste. Pass `fov_offsets=false` or `subpixel=false` to leave a term
out of the model.

[`dr4_fov_offset_prior`](@ref) gives the priors of the field-of-view offsets from the
star's G magnitude, and its BP−RP colour if you have it. For a star brighter than G ≈ 6.5
do pass the colour, as the offsets depend on it: `bp_rp=` to `dr4_fov_offset_prior`, or to
`GaiaDR4AstromObs` if you use the default variables.

## Look at the data first

Without a companion, the five numbers of a Gaia catalogue entry (two coordinates, two proper
motions, one parallax) describe every measurement. A least-squares fit of those five is one
line, tells you whether there is anything left to explain, and gives good starting values:

```@example 1
const REF_EPOCH_MJD = 57936.375   # J2017.5, the reference epoch of Gaia DR4

function five_parameter_fit(transits; ref_epoch=REF_EPOCH_MJD)
    t = (transits.epoch .- ref_epoch) ./ 365.25
    s, c = sind.(transits.scan_pos_angle), cosd.(transits.scan_pos_angle)
    X = [s c s.*t c.*t transits.parallax_factor_al]
    w = 1 ./ transits.centroid_pos_error_al
    ra_offset, dec_offset, pmra, pmdec, plx = (w .* X) \ (w .* transits.centroid_pos_al)
    residuals = transits.centroid_pos_al .- X * [ra_offset, dec_offset, pmra, pmdec, plx]
    return (; ra_offset, dec_offset, pmra, pmdec, plx, residuals)
end

single_star = five_parameter_fit(transits)

fig = Figure(size=(700, 300))
ax = Axis(fig[1, 1], xlabel="MJD", ylabel="along-scan residual [mas]",
          title="Gaia-4: what a single star does not explain")
errorbars!(ax, transits.epoch, single_star.residuals, transits.centroid_pos_error_al, color=:grey)
scatter!(ax, transits.epoch, single_star.residuals, color=transits.fov, colormap=[:steelblue, :darkorange])
fig
```

```@example 1
(; rms_residual_mas = std(single_star.residuals),
   median_error_mas = median(transits.centroid_pos_error_al),
   plx = single_star.plx, pmra = single_star.pmra, pmdec = single_star.pmdec)
```

The residuals scatter several times more than the error bars allow. Something is moving this
star.

## Building the likelihood

The observation's `variables` hold its nuisance parameters. `ra_offset_mas` and
`dec_offset_mas` are the position of the system's barycentre relative to the tangent point,
and `pmra` and `pmdec` its proper motion. The last six lines are the
[calibration terms](@ref dr4-calibration).

```@example 1
fov_prior = dr4_fov_offset_prior(11.91)   # Gaia-4's G magnitude

gaia_obs = GaiaDR4AstromObs(
    transits,
    target = Photocentre,   # what the catalogue source is: the blended, flux-weighted point
    ref    = Barycentre,    # …measured against the system barycentre
    name = "GaiaDR4",
    variables=@variables begin
        astrometric_jitter ~ LogUniform(0.00001, 10)   # mas
        ra_offset_mas  ~ Normal(0, 1000)
        dec_offset_mas ~ Normal(0, 1000)
        pmra  ~ Uniform(-1000, 1000)                   # mas/yr
        pmdec ~ Uniform(-1000, 1000)
        ref_epoch = $REF_EPOCH_MJD
        fov_common_mas ~ fov_prior.common              # mas
        fov_diff_mas   ~ fov_prior.diff
        subpixel_sin_fov1 ~ Normal(0, 1)
        subpixel_cos_fov1 ~ Normal(0, 1)
        subpixel_sin_fov2 ~ Normal(0, 1)
        subpixel_cos_fov2 ~ Normal(0, 1)
    end
)
nothing # hide
```

!!! warning "`plx` is the barycentre's parallax, and not a place for a catalogue prior"
    The parallax comes from the system's own `plx`, which we give a wide prior below. The
    catalogue's parallax and proper motion were derived from *these same measurements*, by a
    fit that knew nothing of your companion. Using them as priors would count the data twice,
    and carry over any bias. They are fine as starting values.

## The model

```@example 1
orbit_ref_epoch = mean(gaia_obs.table.epoch)

A = Body(
    name="A",
    variables=@variables begin
        mass ~ truncated(Normal(0.644, 0.02), lower=0.1)   # host mass [Msol] (Stefansson et al. 2025)
        flux = 1.0                           # the host sets the photocentre's flux scale
    end
)

b = Body(
    name="b",
    about=A,
    variables=@variables begin
        mass ~ LogUniform(0.3mjup, 100mjup)  # companion mass [Msol]; `mjup` is a constant
        flux = 0.0                           # dark companion => the photocentre is the host
        a ~ Uniform(0, 10)                   # AU
        e ~ Uniform(0, 0.99)
        ω ~ UniformCircular()
        i ~ Sine()
        Ω ~ UniformCircular()
        θ ~ UniformCircular()                # position angle at `epoch`
        epoch = $orbit_ref_epoch
    end
)

sys = System(
    name="Gaia4",
    bodies=[A, b],
    observations=[gaia_obs],
    variables=@variables begin
        plx ~ Uniform(0, 100)
    end
)

model = Octofitter.LogDensityModel(sys)
```

A `Photocentre` target needs at least one body to declare a flux, which is what `flux = 1.0`
on `A` is for. `flux = 0.0` on `b` makes the photocentre exactly the host, which is the right
model for a dark companion.

## Initializing and sampling

```@example 1
init_chain = initialize!(model, (;
    plx = single_star.plx,
    observations = (GaiaDR4 = (;
        astrometric_jitter = 0.1,
        ra_offset_mas = single_star.ra_offset,
        dec_offset_mas = single_star.dec_offset,
        pmra = single_star.pmra,
        pmdec = single_star.pmdec,
    ),),
))
octoplot(model, init_chain)
```

An orbit fitted to astrometry alone can have several separate solutions, so parallel
tempering is the safer choice here:

```@example 1
chain, pt = octofit_pigeons(
    model,
    n_chains=32,
    n_rounds=12,
    n_chains_variational=0,
    variational=nothing,
)
nothing # hide
```

If you use HMC ([`octofit`](@ref)) instead, start several chains from different points and
check that they agree.

### [Starting from a published NSS solution](@id nss-starting-points)

If your source has a Gaia non-single-star (NSS) two-body orbit, [`initialize_from_nss!`](@ref)
fetches it and starts the named body from it in one call:

```julia
init_chain = initialize_from_nss!(model; gaia_id=GAIA4_SOURCE_ID, body=b, catalog=:dr4)
```

It maps whichever parameterization your body uses: Thiele-Innes constants directly, or
Campbell elements (including the `Ωx`/`Ωy` pair of a `UniformCircular()`) converted from
them, plus `e`, and `P` or `a`. Everything stays free during sampling.
[`query_nss`](@ref) returns the catalogue row, and [`nss_to_starting_point`](@ref) turns it
into an `initialize!` guess.

!!! warning "Starting points, never priors"
    The NSS solution was fitted to the same measurements. Using it as a prior would use the
    data twice.

## Results

```@example 1
q(v) = round.(quantile(vec(v), (0.16, 0.5, 0.84)), sigdigits=4)

Pday = sqrt.(chain["b_a"].^3 ./ (chain["A_mass"] .+ chain["b_mass"])) .* 365.25

(; period_days = q(Pday),                       # Stefansson et al. 2025: 571.3 ± 1.4
   a_au        = q(chain["b_a"]),
   e           = q(chain["b_e"]),
   i_deg       = q(rad2deg.(chain["b_i"])),
   mass_mjup   = q(chain["b_mass"] ./ mjup),    # Stefansson et al. 2025: 11.8 ± 0.7
   jitter_mas  = q(chain["GaiaDR4_astrometric_jitter"]))
```

The fit recovers the published planet from Gaia data alone: the mass agrees within the errors,
and the period within 1.5σ. Stefansson et al. also had radial velocities, which pin down the period
far better than five years of astrometry can.

!!! note "Check that the sampler has converged"
    In the table that `octofit_pigeons` prints, look for a stable `log(Z₁/Z₀)`, a `min(α)` that is not
    close to zero, and a `restarts` count above zero. Use about twice as many chains as the value of
    `Λ`, and add rounds until the other numbers settle. This model needs all 12 rounds: after 10 it
    had restarted once. See [Samplers](@ref samplers).

```@example 1
octoplot(model, chain)
```

```@example 1
octocorner(model, chain, small=true)
```

[`gaiastarplot`](@ref) draws one posterior sample on the plane of the sky: the star's motion
about the barycentre, with each transit's residual drawn along its own scan angle. Pass the
source's direction (`ra=`/`dec=` in degrees, or `gaia_id=`) to add the annual parallax ellipse
in the corner. It is not to scale, but its shape and orientation are right: a wobble along
that ellipse is the one most easily confused with parallax.

```@example 1
i_max = argmax(vec(chain[:logpost]))
Octofitter.gaiastarplot(model, chain, i_max; ra=ccd.ra0[1], dec=ccd.dec0[1])
```

## [Showing the uncertainty: one panel per period quantile](@id dr4-degeneracy)

A single `gaiastarplot` shows one orbit passing through the transits, and it is easy to read
that picture as *the* answer. It is one draw out of a posterior. The honest version of the
figure is a **grid**: the same data several times, each panel a different draw.
[`gaiastarplot!`](@ref) draws into a cell of a figure you already have:

```@example 1
# Nine draws spread over the period marginal: for each quantile, the draw nearest to it.
P = vec(Pday)
idxs = [argmin(abs.(P .- quantile(P, p))) for p in range(0.05, 0.95, length=9)]

fig = Figure(size=(620, 1000))   # each panel is DataAspect: size the figure to match
axes = Axis[]
for (k, idx) in enumerate(idxs)
    row, col = fldmod1(k, 3)
    ax = Octofitter.gaiastarplot!(fig[row, col], model, chain, idx;
        axis=(; title="P = $(round(P[idx], digits=1)) d", titlesize=13, xlabel="", ylabel=""))
    push!(axes, ax)
end

# Shared scale, and decorations only on the outside edges.
linkaxes!(axes...)
for (k, ax) in enumerate(axes)
    row, col = fldmod1(k, 3)
    hidexdecorations!(ax; ticks=false, grid=false)
    hideydecorations!(ax; ticks=false, grid=false)
    row == 3 && (ax.xticklabelsvisible = true)
    col == 1 && (ax.yticklabelsvisible = true)
end
Label(fig[4, 1:3], "Δα* [mas]")
Label(fig[1:3, 0], "Δδ [mas]", rotation=pi/2)
colgap!(fig.layout, 8)
rowgap!(fig.layout, 8)
fig
```

Every panel shows the same transits; only the orbit differs. Each transit constrains the
star's position along **one** direction, so ellipses of somewhat different shape and
orientation thread the same scan lines about equally well. The differences between panels
*are* the posterior width. The same loop works for any parameter you are worried about.

## Beyond a compact orbit

Gaia-4's orbit is small and closes three times during the mission, so the simple model above
is enough. Two refinements matter for other targets.

### [Anchoring the frame to the star](@id dr4-anchored)

The model above samples the *barycentre's* parallax, proper motion and position offset.
The data measure none of them: every transit is a position of the **photocentre** — here
the host star, since `b` is dark. For Gaia-4 the difference is small and the wide priors
absorb it. For a massive companion on a wide orbit (such as Gaia BH3), the star's motion
about the barycentre is large and the orbit unclosed, so the barycentric frame becomes
degenerate with the orbit and the sampler crawls along a ridge.

The fix is to sample what the data measure and *derive* the barycentre. A **deferred
system line** — one that names a body — can solve `system_interim`, a system built from
this model's own bodies, and ask where the star sits relative to the barycentre in the
current draw:

```julia
gaia_obs = GaiaDR4AstromObs(
    transits,
    target = Photocentre,
    ref    = Barycentre,
    name="GaiaDR4",
    variables=@variables begin
        astrometric_jitter ~ LogUniform(0.00001, 10)
        fov_common_mas ~ fov_prior.common
        fov_diff_mas   ~ fov_prior.diff
        subpixel_sin_fov1 ~ Normal(0, 1)
        subpixel_cos_fov1 ~ Normal(0, 1)
        subpixel_sin_fov2 ~ Normal(0, 1)
        subpixel_cos_fov2 ~ Normal(0, 1)
        # The reference-point motion now comes from the system block:
        ra_offset_mas  = system.bary_ra_offset_mas
        dec_offset_mas = system.bary_dec_offset_mas
        pmra  = system.bary_pmra
        pmdec = system.bary_pmdec
        ref_epoch = $REF_EPOCH_MJD
    end
)

sys = System(
    name="Gaia4",
    bodies=[A, b],
    observations=[gaia_obs],
    variables=@variables begin
        # Sample the star's own solution — the quantities the data measure…
        plx_A   ~ Uniform(0, 100)
        pmra_A  ~ Uniform(-1000, 1000)
        pmdec_A ~ Uniform(-1000, 1000)
        ra_offset_A_mas  ~ Normal(0, 1000)
        dec_offset_A_mas ~ Normal(0, 1000)
        # …and derive the barycentre's by subtracting A's modelled motion about it.
        plx_interim = plx_A                                    # distance for the solve below
        Δ = anchor_offsets(system_interim, :A, $REF_EPOCH_MJD) # deferred: names a body
        plx = barycentre_parallax(plx_A, Δ.dz)
        bary_pmra  = pmra_A  - Δ.pmra
        bary_pmdec = pmdec_A - Δ.pmdec
        bary_ra_offset_mas  = ra_offset_A_mas  - Δ.ra_cosdec
        bary_dec_offset_mas = dec_offset_A_mas - Δ.dec
    end
)
```

Nothing downstream changes — the frame still means the barycentre, and the likelihood
reads the same variables. What changed is which direction the sampler moves: `pmra_A` is
pinned by the data whatever the mass ratio does. The parallax is covered too:
[`barycentre_parallax`](@ref) converts the star's parallax to the barycentre's exactly,
using the star's line-of-sight offset `Δ.dz` — about `dz·plx²/2×10⁸` mas, negligible
here but not for a nearby wide binary. Priors on the anchored variables transfer with
volume factor 1 (see [`AnchoredFrame`](@ref)'s docstring for the Jacobian).

Starting values follow the sampled names — `plx_A = single_star.plx, pmra_A = single_star.pmra, …`
instead of `plx`, and the observation block now needs only `astrometric_jitter` and the
calibration terms. What
anchoring does *not* buy is a licence to pin: `single_star.plx` is still a single-star fit
that the very orbit you are fitting can bias, so it makes a starting point, not a tight
prior.

[`AnchoredFrame`](@ref) packages these lines for models whose frame is in the system
block, as in the next section. Its docstring gives the Jacobian in full.

!!! note "How `system_interim` works"
    `system_interim` is a `PlanetOrbits.System` built from this model's own bodies. It exists
    only in deferred system lines: a body block cannot see it, because it is built from the
    bodies, and an observation block must not, because observations are evaluated against the
    final system. It has no absolute frame, which is what these lines are computing. It does
    need a distance, which is what the non-deferred `plx_interim` gives it. A model that never
    mentions it pays nothing.

### [The absolute frame: perspective acceleration and wide pairs](@id dr4-absolute)

The models above use a *parallax-only* frame: the observation's reference point moves in
a straight line on the tangent plane, at a constant parallax. That is right for Gaia-4.
It leaves out what a full 3D propagation adds:

- **Perspective acceleration.** A star's radial velocity changes its distance, and with
  it the proper motion and parallax. Over the DR4 window this is about 5 mas for
  Barnard's star, against per-transit errors of 0.05–0.1 mas.
- **The change of parallax with distance.** About 0.18 mas across DR4 for Barnard's
  star.
- **Wide pairs.** The two resolved components of a wide pair are two DR4 sources, each
  arcseconds from the barycentre and each with its own tangent point. They have to be
  placed on the sphere and projected exactly. A first-order sum of tangent-plane offsets
  is wrong by about 0.4–0.8 mas for a 300 au pair at 13.5 pc and δ = 70°.

Define the full absolute frame (`plx, ra, dec, pmra, pmdec, rv, ref_epoch`) in the system
block, and `GaiaDR4AstromObs` takes its reference point from it.

**The absolute frame is Gaia DR4's.** The system's `ra`, `dec`, `pmra` and `pmdec` are
the barycentre's position and proper motion *in the DR4 frame* at `ref_epoch`, so the
DR4 observation has no zero-point offset of its own. Other absolute datasets in the same
model carry their offsets to DR4, the way every clock is converted into one reference
timescale. This is the frame to use when you combine DR4 with
[Hipparcos or Tycho-2 positions](@ref hiptyc), as the
[RV](@ref fit-rv-dr4) and [relative astrometry](@ref astrom-dr4-rv) tutorials do.

Three things change in the observation:

- It declares **no** reference-point variables. `ra_offset_mas`, `dec_offset_mas`,
  `pmra`, `pmdec` and `ref_epoch` belong to the system now, and declaring any of them is
  an error at build time.
- It needs the **tangent point** `(ra0, dec0)` that `centroid_pos_al` is counted from.
  DR4 epoch tables carry it as columns, and `reduce_dr4_transits` keeps them. For a table
  without them, pass `tangent_point=(ra0, dec0)`.
- Its `ref` must be `Barycentre`, because the frame describes the barycentre.

The DR4 position is known to a fraction of a mas, while `ra` and `dec` are in degrees.
Sample mas offsets from a catalogue position (the tangent point is a convenient one) and
derive the angles from them. The derived `ra` and `dec` are what the frame is built
from:

```julia
const RA0, DEC0 = first(transits.ra0), first(transits.dec0)   # the tangent point

gaia_obs = GaiaDR4AstromObs(
    transits,
    target = Photocentre,
    ref    = Barycentre,
    name   = "GaiaDR4",
    # No `variables`: with the reference point in the system block, the default ones
    # (`astrometric_jitter` and the calibration terms) are all this observation needs.
)

sys = System(
    name = "Gaia4",
    bodies = [A, b],
    observations = [gaia_obs],
    variables = @variables begin
        plx ~ Uniform(0, 100)
        # The barycentre's DR4 position at ref_epoch, as mas offsets from the tangent point…
        Δra_mas  ~ Normal(0, 1000)
        Δdec_mas ~ Normal(0, 1000)
        # …and the angles the frame is built from, derived from them.
        ra  = $RA0 + Δra_mas / (3.6e6 * cosd($DEC0))
        dec = $DEC0 + Δdec_mas / 3.6e6
        pmra  ~ Uniform(-1000, 1000)   # mas/yr
        pmdec ~ Uniform(-1000, 1000)
        rv ~ Normal(0, 50_000)         # m/s; reaches the data through perspective acceleration
        ref_epoch = $REF_EPOCH_MJD
    end
)
```

`rv` is the barycentre's radial velocity. Without RV data it is constrained only through
perspective acceleration, which is negligible for Gaia-4 but not for a fast, nearby star.
An RV likelihood in the same model constrains it directly.

#### [Two sources, one frame](@id dr4-two-sources)

The components of a resolved wide pair are two `GaiaDR4AstromObs`, one per DR4 source,
each against its own tangent point. They need nothing tied together. Both read the one
frame, so the model predicts their separation and relative motion, and the data
constrain them. To keep the sampler off the frame–orbit ridge described
[above](@ref dr4-anchored), anchor the frame to one component with
[`AnchoredFrame`](@ref). Its anchor position takes the same mas-offset form:

```julia
obs_A = GaiaDR4AstromObs(transits_A; target = A, ref = Barycentre, name = "DR4_A",
                         tangent_point = (RA0_A, DEC0_A))
obs_B = GaiaDR4AstromObs(transits_B; target = B, ref = Barycentre, name = "DR4_B",
                         tangent_point = (RA0_B, DEC0_B))

sys = System(
    name = "wide pair",
    bodies = [A, B],
    observations = [obs_A, obs_B],
    variables = AnchoredFrame(A; ref_epoch = REF_EPOCH_MJD, variables = @variables begin
        # A's own DR4 position, as mas offsets from its catalogue position…
        Δra_A  ~ Normal(0, 1000)
        Δdec_A ~ Normal(0, 1000)
        ra_A  = $RA0_A + Δra_A / (3.6e6 * cosd($DEC0_A))
        dec_A = $DEC0_A + Δdec_A / 3.6e6
        # …and the rest of A's solution. AnchoredFrame derives the barycentre's from these.
        plx_A   ~ Uniform(0, 200)
        pmra_A  ~ Uniform(-2000, 2000)
        pmdec_A ~ Uniform(-2000, 2000)
        rv_A    ~ Normal(0, 50_000)
    end)
)
```

Each source's position is its excursion from the barycentre, composed with the frame on
the sphere and projected about that source's own tangent point. Its parallax is its own,
`1000 / (d + Δz)`. If a component is itself an unresolved binary, make its `target` a
photocentre over that pair, e.g. `Photocentre(:G, (Aa, Ab))`. The test suite runs this
example on simulated tables (`test/v2/gaia-dr4-frame.jl`).

