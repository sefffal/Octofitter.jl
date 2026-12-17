# Fitting Gaia DR4 Pre-Release Epoch Astrometry

In June 2026 ESA pre-released Gaia DR4 epoch astrometry for **12 sources**. Unlike the
[Gaia DR4 Simulation](@ref data-simulation-dr4) tutorial — which generates *synthetic*
epoch astrometry from a scan law — this tutorial fits **real Gaia epoch astrometry**.

We will fit **Gaia-4b**, a ~11.8 M<sub>jup</sub> companion on a ~571 day orbit
(Stefansson et al. 2025), from its along-scan measurements alone.

!!! note "Data provenance and credit"
    The data used here is derived from
    [`gaia-dr4-prerelease-epoch-astrometry_2026-06-26.zip`](https://www.cosmos.esa.int/web/gaia/dr4-prerelease).

    * Detailed information: <https://www.cosmos.esa.int/web/gaia/dr4-prerelease>
    * Data license: <https://www.cosmos.esa.int/web/gaia-users/license>
    * Acknowledgement and citation instructions:
      <https://gea.esac.esa.int/archive/documentation/GDR3/Miscellaneous/sec_credit_and_citation_instructions/>

    If you use this data in a publication, please follow ESA/DPAC's acknowledgement
    and citation instructions above.

## Setup

```julia
using Octofitter
using Distributions
using CairoMakie
using CSV, DataFrames
using Statistics
using Pigeons
```


## Loading the data

The pre-release ships as a VOTABLE, which needs a little massaging before it can be
used (see [Where these files came from](@ref dr4-prerelease-votable) at the bottom of
this page if you're curious). To keep this tutorial focused on the modelling, we ship
ready-to-use CSV extracts of three of the twelve pre-released sources with the
documentation — download them directly and read them with `CSV.read`:

| File | Source | `source_id` |
|---|---|---|
| [`gaia4_epoch_astrometry.csv`](https://github.com/sefffal/Octofitter.jl/blob/main/docs/src/gaia4_epoch_astrometry.csv) | Gaia-4 (G = 11.91) | `1457486023639239296` |
| [`gaia_bh3_epoch_astrometry.csv`](https://github.com/sefffal/Octofitter.jl/blob/main/docs/src/gaia_bh3_epoch_astrometry.csv) | Gaia BH3 (G = 11.23) | `4318465066420528000` |
| [`hd114762_epoch_astrometry.csv`](https://github.com/sefffal/Octofitter.jl/blob/main/docs/src/hd114762_epoch_astrometry.csv) | HD 114762 (G = 7.15) | `3937211745905473024` |

This tutorial fits the first; the other two are described under
[Other pre-released sources](@ref dr4-prerelease-others) below. The same code runs on
all three, and on any table you extract yourself from the VOTABLE.

```julia
const GAIA4_SOURCE_ID = 1457486023639239296
const REF_EPOCH_MJD   = 57936.375   # Gaia DR4 reference epoch, J2017.5

ccd = CSV.read(joinpath(@__DIR__, "gaia4_epoch_astrometry.csv"), DataFrame, comment="#")
println("$(nrow(ccd)) CCD-level observations, $(length(unique(ccd.transit_id))) transits")
```

This gives one row per **CCD observation**: 1077 rows spread over 109 transits.
The columns are:

| Column | Units | Meaning |
|---|---|---|
| `source_id` | — | Gaia DR3 source identifier (constant within one file) |
| `transit_id` | — | Groups the CCD observations belonging to one field-of-view transit |
| `epoch` | MJD | Observation time (converted from TCB nanoseconds — see below) |
| `scan_pos_angle` | **degrees** | Position angle of the scan, ψ |
| `centroid_pos_al` | mas | Along-scan centroid offset from the reference point |
| `centroid_pos_error_al` | mas | Formal along-scan centroid uncertainty |
| `ipd_error_al` | mas | Image parameter determination uncertainty |
| `sub_pixel_coord` | pix | Where in a pixel the image centre fell, along scan |
| `g_mag` | mag | G magnitude of the transit |
| `parallax_factor_al` | — | Along-scan parallax factor (one value per transit) |
| `used_by_agis_al` | bool | Whether this CCD observation was used in the astrometric solution |
| `outlier_flag` | 0/1 | `0` where `used_by_agis_al` is true; `GaiaDR4AstromObs` skips rows with `outlier_flag > 0` |

!!! note "Angles are in degrees, exactly as the archive publishes them"
    `scan_pos_angle` is the only angle-like column, and these CSVs carry it in
    **degrees** — the unit declared in the VOTABLE (`unit="deg"`), unmodified.
    `GaiaDR4AstromObs` takes degrees and converts to radians internally, so a table read
    straight out of the Gaia archive needs no unit conversion at all. There is no
    `deg2rad` step anywhere in this tutorial.

    (This changed in Octofitter v9: v8's `GaiaDR4AstromObs` expected radians. If you are
    porting a v8 script, delete the `deg2rad.` you applied to `scan_pos_angle` — a scan
    angle silently read in the wrong unit is one of the easier ways to get a
    plausible-looking but wrong posterior.)

## [From CCD observations to transit-level data](@id dr4-prerelease-reduction)

Gaia records roughly 9 usable CCD observations per field-of-view transit (SM, then
AF1–AF9). These are taken seconds apart, so for orbit fitting they carry essentially the
same astrometric information but are *not* statistically independent — their errors share
attitude and calibration systematics.

We therefore collapse each transit down to a single measurement, with
[`reduce_dr4_transits`](@ref):

```julia
transit_level_data = reduce_dr4_transits(ccd)

println("$(length(transit_level_data)) transits over ",
        round((maximum(transit_level_data.epoch) - minimum(transit_level_data.epoch))/365.25, digits=2),
        " yr")
```

For Gaia-4 this leaves **93 transits** spanning MJD 57038.6 – 58843.2 (4.94 yr, a bit
over three orbits at the published 571 day period).

It takes the table of one source, either flattened as here or as the archive publishes it
(one row per transit, with arrays of 10 CCD values), and does three things:

* **It keeps the CCD observations AGIS used** (`used_by_agis_al`), which is Gaia's own
  outlier rejection at CCD level.
* **It takes the location of a Student-t distribution** (three degrees of freedom) through
  each transit's centroids. The centroids are heavy-tailed, so a plain mean will not do.
  The Student-t location is as robust as a median to the one or two CCD windows that go
  bad in a transit, and about 10% less noisy. Its scale combines the formal per-CCD errors
  with one extra scatter for the star, fitted to all its transits together.
* **It fits and removes a sub-pixel sinusoid.** Bright stars keep an error that repeats
  with the position of the image centre within a pixel. For saturated stars, G ≲ 6, its
  amplitude is typically 0.2–0.5 mas in every CCD centroid, larger than the signal of
  most planets. `reduce_dr4_transits` fits one sine and one cosine in each of Gaia's two
  fields of view. It uses only the differences between the CCDs of a transit. A companion
  moves all of those together, so this fit cannot absorb an orbit.

There is no magnitude threshold: every star gets the same treatment, and for a faint one
the fitted amplitude comes out near zero. To see yours:

```julia
unique((fov=r.fov, sin=r.subpixel_sin_ref, cos=r.subpixel_cos_ref) for r in transit_level_data)  # mas
```

Gaia-4, at G = 11.9, gives amplitudes of 0.02–0.03 mas.

`scan_pos_angle` is averaged over the transit. It drifts by at most ~0.002° (a few
arcseconds) across the ~45 s a transit takes to cross the focal plane, which moves the
projected abscissa by ≲0.004 mas.

!!! note "What this reduction does and does not model"
    The error bars describe the scatter of the CCD observations *within* a transit. They
    cannot include what all the CCDs of a transit share, such as the attitude error, so
    keep the `astrometric_jitter` parameter below. As always with pre-release data, check
    that your conclusions are not sensitive to the reduction before publishing them, for
    instance by re-running with `reduce_dr4_transits(ccd; nu=10)`, or with
    `subpixel=false` for a faint star.

### [Two calibration terms in the fit](@id dr4-prerelease-calibration)

Given a table from `reduce_dr4_transits`, [`GaiaDR4AstromObs`](@ref) includes two
calibration terms in the model by default:

| Term | Variables | What it is |
|---|---|---|
| Field-of-view offsets (`fov_offsets`) | `fov_common_mas`, `fov_diff_mas` | A constant along-scan offset in each of Gaia's two fields of view, as their mean and their difference (following − preceding). It depends on magnitude and colour, and is largest for bright stars. |
| Sub-pixel sinusoid (`subpixel`) | `subpixel_sin_fov1`, `subpixel_cos_fov1`, `subpixel_sin_fov2`, `subpixel_cos_fov2` | The coefficients fitted above. Sampling them carries their uncertainty into your orbit instead of trusting the fitted values. |

If you leave out the observation's `variables`, these six and an `astrometric_jitter` are
added for you. **If you write the block yourself, it replaces the default one**, and you
add the lines by hand, as the examples on this page do. Leaving them out is an error that
prints the lines to paste. Pass `fov_offsets=false` or `subpixel=false` to leave a term
out of the model.

[`dr4_fov_offset_prior`](@ref) gives the priors of the field-of-view offsets from the
star's G magnitude, and its BP−RP colour if you have it. For a bright star pass the
colour, as the offsets depend on it: `bp_rp=` to `dr4_fov_offset_prior`, or to
`GaiaDR4AstromObs` if you use the default variables.

## Building the likelihood

The astrometric nuisance parameters live in the likelihood's own `@variables` block. The
frame zero-point offsets (`ra_offset_mas`, `dec_offset_mas`) absorb the difference between
the DR3 catalogue position and the DR4 frame, and `pmra`/`pmdec` are the barycentre's
proper motion. The last six lines are the [calibration terms](@ref dr4-prerelease-calibration).

```julia
fov_prior = dr4_fov_offset_prior(11.91)   # Gaia-4's G magnitude

gaia_obs = GaiaDR4AstromObs(
    transit_level_data,
    target = Photocentre,   # what the catalogue source is: the blended, flux-weighted point
    ref    = Barycentre,    # ...measured against the system barycentre
    name="GaiaDR4",
    variables=@variables begin
        astrometric_jitter ~ LogUniform(0.00001, 10)   # mas
        ra_offset_mas  ~ Normal(0, 1000)               # frame zero-point (absorbs DR3<->DR4 offset)
        dec_offset_mas ~ Normal(0, 1000)
        pmra  ~ Uniform(-1000, 1000)                   # mas/yr
        pmdec ~ Uniform(-1000, 1000)
        ref_epoch = $REF_EPOCH_MJD
        fov_common_mas ~ fov_prior.common               # mas
        fov_diff_mas   ~ fov_prior.diff
        subpixel_sin_fov1 ~ Normal(0, 1)
        subpixel_cos_fov1 ~ Normal(0, 1)
        subpixel_sin_fov2 ~ Normal(0, 1)
        subpixel_cos_fov2 ~ Normal(0, 1)
    end
)

# The observation carries data, references and variables only, so query the DR3
# solution explicitly when you need it:
sol = Octofitter._query_gaia_dr3(gaia_id=GAIA4_SOURCE_ID)
println("DR3 solution: plx=$(sol.parallax)  pmra=$(sol.pmra)  pmdec=$(sol.pmdec)")
```

The parallax the likelihood uses comes from the system's own `plx`; there is nothing to
forward into the observation's block.

!!! warning "`plx` is the barycentre's parallax, not the photocentre's"
    The frame's `plx` places the system's *barycentre*, while what the epoch astrometry
    actually constrains is the parallax of the **photocentre**. For a compact orbit the
    two are the same to well within the errors. For a wide one they are not, and a model
    that pins `plx` tightly to a catalog value — which was itself fitted as a single-star
    photocentre solution — can produce a posterior with a long curved ridge that samplers
    struggle to explore. The model below keeps `plx` wide, which is all a compact orbit
    needs. If yours is wide compared to the mission baseline, sample the *star's*
    quantities instead and let the model derive the barycentre's — see
    [Anchoring the frame to the star](@ref dr4-prerelease-anchored) — and check the
    `plx`–`a`–`mass` corner either way.

!!! note "`_query_gaia_dr3` is internal for now"
    The leading underscore is deliberate: the archive query layer will be replaced once
    the DR4 TAP endpoints are published, at which point the intent is that you pass a
    `gaia_id` and Octofitter fetches everything it needs. Until then, treat this call as
    a convenience whose signature may change.

## The model

```julia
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
        a ~ Uniform(0, 10)                   # AU  (Gaia-4b is at ~1.17 AU)
        e ~ Uniform(0, 0.99)
        ω ~ UniformCircular()
        i ~ Sine()
        Ω ~ UniformCircular()
        θ ~ UniformCircular()                # position angle at `epoch`
        # `θ` + `epoch` is a phase parametrization the orbit constructor accepts
        # directly, and an orbit's total mass comes from the hierarchy.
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

model = Octofitter.LogDensityModel(sys; verbosity=4)
```

There is no system-level `M` any more: each body carries its own `mass`, and an orbit's
total mass comes from the hierarchy. A `Photocentre` target needs at least one body to
declare a flux, which is what `flux = 1.0` on `A` is for; `flux = 0.0` on `b` makes the
photocentre exactly the host, which is the right model for a dark companion.

### [Anchoring the frame to the star](@id dr4-prerelease-anchored)

The model above samples the *barycentre's* parallax, proper motion and position offset.
The data measure none of them: every transit is a position of the **photocentre** — here
the host star, since `b` is dark. For Gaia-4 the difference is small and the wide priors
absorb it. For a massive companion on a wide orbit (Gaia BH3, below), the star's motion
about the barycentre is large and the orbit unclosed, so the barycentric frame becomes
degenerate with the orbit and the sampler crawls along a ridge.

The fix is to sample what the data measure and *derive* the barycentre. A **deferred
system line** — one that names a body — can solve `system_interim`, a system built from
this model's own bodies, and ask where the star sits relative to the barycentre in the
current draw:

```julia
gaia_obs = GaiaDR4AstromObs(
    transit_level_data,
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

Starting values follow the sampled names — `plx_A = sol.parallax, pmra_A = sol.pmra, …`
instead of `plx`, and the observation block now needs only `astrometric_jitter` and the
calibration terms. What
anchoring does *not* buy is a licence to pin: `sol.parallax` is still a single-star fit
that the very orbit you are fitting can bias, so it makes a starting point, not a tight
prior.

[Anchoring the frame to a source](@ref g23h-anchored) explains the mechanism —
`system_interim`, [`anchor_offsets`](@ref), the Jacobian — and [`AnchoredFrame`](@ref)
packages these lines for observation types that keep the frame in the system block.

### [The absolute frame: perspective acceleration and wide pairs](@id dr4-prerelease-absolute)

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
timescale. (`G23HObs`, whose catalogues are in the DR3 frame, does not carry one yet.)

Three things change in the observation:

- It declares **no** reference-point variables. `ra_offset_mas`, `dec_offset_mas`,
  `pmra`, `pmdec` and `ref_epoch` belong to the system now, and declaring any of them is
  an error at build time.
- It needs the **tangent point** `(ra0, dec0)` that `centroid_pos_al` is counted from.
  DR4 epoch tables carry it as columns. The CSVs in this tutorial record it in their
  header, so pass it as `tangent_point`.
- Its `ref` must be `Barycentre`, because the frame describes the barycentre.

The DR4 position is known to a fraction of a mas, while `ra` and `dec` are in degrees.
Sample mas offsets from a catalogue position (the tangent point is a convenient one) and
derive the angles from them. The derived `ra` and `dec` are what the frame is built
from:

```julia
const RA0, DEC0 = 209.506326888, 31.695499700   # Gaia-4's tangent point (CSV header)

gaia_obs = GaiaDR4AstromObs(
    transit_level_data,
    target = Photocentre,
    ref    = Barycentre,
    name   = "GaiaDR4",
    tangent_point = (RA0, DEC0),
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

#### Two sources, one frame

The components of a resolved wide pair are two `GaiaDR4AstromObs`, one per DR4 source,
each against its own tangent point. They need nothing tied together. Both read the one
frame, so the model predicts their separation and relative motion, and the data
constrain them. To keep the sampler off the frame–orbit ridge described
[above](@ref dr4-prerelease-anchored), anchor the frame to one component with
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

## Initializing and sampling

```julia
init_chain = initialize!(model, (;
    plx = sol.parallax,
    bodies = (
        A = (; mass = 0.644),
        b = (; mass = 11.8mjup, a = 1.17, e = 0.1, i = 1.0),
    ),
    observations = (GaiaDR4 = (
        astrometric_jitter = 0.1,
        ra_offset_mas = 0.0,
        dec_offset_mas = 0.0,
        pmra = sol.pmra,
        pmdec = sol.pmdec,
    ),),
))
octoplot(model, init_chain)
```

Starting values nest under `bodies=` now, not `planets=`, and the host star is a body like
any other, so its mass is initialized in the same place.

### [Seeding from a published NSS solution](@id nss-starting-points)

If your source has a Gaia Non-Single Star two-body orbit, [`initialize_from_nss!`](@ref)
fetches it and seeds the named body from it in one call:

```julia
init_chain = initialize_from_nss!(model; gaia_id=GAIA4_SOURCE_ID, body=b)
```

It maps whichever parameterization your body uses — Thiele-Innes constants directly, or
Campbell elements (including the `Ωx`/`Ωy` pair of a `UniformCircular()`) converted from
them — plus `e`, and `P` or `a`. Everything stays free during sampling; the solution only
anchors the search. The pieces are also available separately:
[`query_nss`](@ref) returns the catalogue row, [`nss_to_starting_point`](@ref) turns it
into an `initialize!` guess, and [`nss_to_model_chain`](@ref) builds a throwaway
model and chain from the published values and their error bars, to plot the NSS orbit
beside your own posterior:

```julia
nss_model, nss_chain = nss_to_model_chain(query_nss(gaia_id=GAIA4_SOURCE_ID))
octoplot(nss_model, nss_chain)
pairplot("This fit" => chain, "NSS" => nss_chain)
```

!!! warning "Starting points, never priors"
    Fitting the same astrometry the NSS solution was fitted to, with that solution as a
    prior, uses the data twice — and NSS error bars can be optimistic on top of that. Use
    these values to start the search and to compare against, not to constrain it.

Astrometry-only orbit fits are strongly multi-modal, so parallel tempering is the safer
choice here:

```julia
chain, pt = octofit_pigeons(
    model,
    n_chains=16,
    n_rounds=8,
    n_chains_variational=0,
    variational=nothing,
)
```

!!! tip "An astrometry-only fit wants parallel tempering"
    This fit runs under [`octofit_pigeons`](@ref) with a non-variational reference
    (`n_chains_variational=0`, `variational=nothing`), which is what an astrometry-only
    posterior wants. Dropping to HMC here is a real downgrade: seed it well
    ([`initialize!`](@ref) / [`startingpoints!`](@ref)) and check carefully for missed
    modes if you do.

## Results

```julia
q(v) = round.(quantile(v, (0.16, 0.5, 0.84)), sigdigits=5)

a    = vec(chain["b_a"])
e    = vec(chain["b_e"])
inc  = vec(chain["b_i"])
mb   = vec(chain["b_mass"]) ./ mjup           # Msol -> Mjup, for comparison with the paper
Mtot = vec(chain["A_mass"]) .+ vec(chain["b_mass"])
Pday = sqrt.(a.^3 ./ Mtot) .* 365.25

println("period  [day] : ", q(Pday), "   (Stefansson et al. 2025: 571.3 ± 1.4)")
println("a       [AU]  : ", q(a))
println("e             : ", q(e))
println("i       [deg] : ", round.(rad2deg.(quantile(inc, (0.16, 0.5, 0.84))), digits=1))
println("mass_b  [Mjup]: ", q(mb),   "   (Stefansson et al. 2025: 11.8 ± 0.7)")
```

The chain columns follow the bodies: `b_mass` and `A_mass`, both in solar masses.

And the usual plots:

```julia
octoplot(model, chain)
```

```julia
# A single posterior draw, plotted against the Gaia along-scan data.
# As with RV, this only works for individual draws: the Gaia points are "detrended"
# using the parameters of that particular draw.
#
# `GaiaDR4AstromObs` declares an `:along_scan` plot channel, so the generic panel covers
# the abscissa-vs-time view — restrict the PosteriorSeries to the draw you want:
idx = rand(1:size(chain, 1))
octoplot(Octofitter.PosteriorSeries(model, chain; ii=[idx]))

# `gaiastarplot` is the sky-plane version of the same draw: the reflex track with each
# transit's residual re-projected along its own scan angle.
#
# `gaia_id=` is what puts the annual parallax ellipse in the corner (faint, not to
# scale, correct shape and orientation — read the reflex loop against it). The
# ellipse needs the source's sky direction, and this model has no absolute frame to
# take it from: the abscissae measure offsets, so `plx` is the only frame quantity
# sampled. Without `gaia_id=` (or `ra=`/`dec=` in degrees) the panel simply draws
# without it.
Octofitter.gaiastarplot(model, chain, idx; gaia_id=GAIA4_SOURCE_ID)
```

```julia
using PairPlots
octocorner(model, chain, small=true)
```

## [Showing the degeneracy: one panel per period quantile](@id dr4-prerelease-degeneracy)

A single `gaiastarplot` shows one orbit passing through the transits, and it is very
easy to read that picture as *the* answer. It is not: it is one draw out of a posterior
that, for an astrometry-only fit, can be broad and is often multi-modal. The honest
version of the figure is a **grid** — the same data, several times, each panel a
different draw taken from across the period marginal.

[`gaiastarplot!`](@ref) draws into a cell of a figure you already have, so this is a
loop over grid positions. Its third argument is the row index of the draw, which is what
turns a set of quantiles into a set of panels:

```julia
# The period marginal. `a` is sampled and the total mass comes from the hierarchy,
# so the period is derived per draw rather than being a chain column.
Pday = sqrt.(vec(chain["b_a"]).^3 ./
             (vec(chain["A_mass"]) .+ vec(chain["b_mass"]))) .* 365.25

# Nine draws spread over the marginal: for each quantile, the draw whose period
# is nearest to it. (`argmin` on |P - quantile| — the quantile itself is not a
# draw, and we want a real posterior sample, orbit and nuisance parameters and
# all, not an interpolation between two of them.)
probs = range(0.05, 0.95, length=9)     # 5th to 95th percentile, nine panels
idxs  = [argmin(abs.(Pday .- quantile(Pday, p))) for p in probs]

fig = Figure(size=(620, 1000))   # each panel is DataAspect: size the figure to match
axes = Axis[]
for (k, idx) in enumerate(idxs)
    i, j = fldmod1(k, 3)
    ax = Octofitter.gaiastarplot!(fig[i, j], model, chain, idx;
        axis=(; title="P = $(round(Pday[idx], digits=1)) d", titlesize=13,
                xlabel="", ylabel=""))
    push!(axes, ax)
end

# Shared scale, and decorations only on the outside edges.
linkaxes!(axes...)
for (k, ax) in enumerate(axes)
    i, j = fldmod1(k, 3)
    hidexdecorations!(ax; ticks=false, grid=false)
    hideydecorations!(ax; ticks=false, grid=false)
    i == 3 && (ax.xticklabelsvisible = true)
    j == 1 && (ax.yticklabelsvisible = true)
end
Label(fig[4, 1:3], "Δα* [mas]")
Label(fig[1:3, 0], "Δδ [mas]", rotation=pi/2)
colgap!(fig.layout, 8)
rowgap!(fig.layout, 8)
fig
```

![3x3 grid of gaiastarplot panels, one per period quantile](assets/gaia4-period-quantile-grid.png)

**Read it as a caption.** Every panel shows the same 93 transits; only the orbit differs.
Ellipses of visibly different shape, size and orientation all thread the same scan lines
about equally well, because each transit constrains the source's position along **one**
direction — the measurement is a line, not a point — and the frame zero-point, proper
motion and jitter parameters absorb a good deal of what is left over. The differences
between panels *are* the posterior width, drawn in the space where you can judge them,
and a single best-fit track cannot show you any of it.

Because the panels share a scale, they are directly comparable. Read both what changes
and what does not: for Gaia-4 the period is pinned to about ±1% across the whole 5th-to-95th
percentile range, so all nine titles are nearly the same number, while the eccentricity and
the orientation of the ellipse wander noticeably. That is the useful, publishable statement
— *this* is tight, *that* is not — and it is exactly what the grid makes visible. On a
system with only half an orbit of coverage — Gaia BH3, below — expect the tracks themselves
to disagree far more.

!!! tip "Please put this figure in your paper"
    We would encourage showing a grid like this alongside the usual single best-fit
    track. It costs one extra figure and it tells the reader what the posterior actually
    supports, which a MAP orbit drawn on its own quietly overstates. The same loop works
    for any parameter you are worried about — take the quantiles of `b_mass` or
    `b_e` instead of the period, or of `b_i` if the inclination is what your mass
    depends on.

    The grid is a *visual* check, not a replacement for the corner plot: it shows how
    different the orbits look, while `octocorner` shows how the parameters covary. They
    answer different questions and it is worth showing both.

## [Other pre-released sources](@id dr4-prerelease-others)

Two more of the twelve pre-released sources are shipped with the documentation as CSVs
in the same format, so the code above runs on them unchanged — only the file name,
`source_id` and G magnitude differ:

```julia
bh3 = reduce_dr4_transits(CSV.read(
    joinpath(@__DIR__, "gaia_bh3_epoch_astrometry.csv"), DataFrame, comment="#"))

hd114762 = reduce_dr4_transits(CSV.read(
    joinpath(@__DIR__, "hd114762_epoch_astrometry.csv"), DataFrame, comment="#"))
```

**Gaia BH3** (`4318465066420528000`, α = 294.82785°, δ = +14.93092°, G = 11.23) is the
nearby dormant black hole of Gaia Collaboration et al. (2024): a ~33 M⊙ companion to a
metal-poor giant on a ~11.6 yr orbit. The pre-release gives 631 usable CCD observations
over 64 transits; after `reduce_dr4_transits` that is **63 transits** spanning MJD 56957.6 –
58818.6 (5.10 yr), which is only about half an orbital period — a good example of a
system where the orbit is *not* closed by the DR4 baseline alone, where the priors on
`a` and `mass` matter, and where
[anchoring the frame to the star](@ref dr4-prerelease-anchored) pays off. Its DR3 RUWE
is 3.41.

**HD 114762** (`3937211745905473024`, G = 7.15, ϖ = 26.2 mas) is the historically
interesting one: the companion announced by Latham et al. (1989) as the first
extrasolar-planet candidate, whose minimum mass of ~11 M<sub>jup</sub> turned out to be
a low-mass *star* seen nearly face-on once Gaia astrometry constrained the inclination
(Kiefer 2019). Its DR3 RUWE is 3.16 and it carries a DR3 non-single-star solution, so
there is a real astrometric signal here to recover, and a published astrometric orbit to
check a fit against.

It is also the cautionary example of the three. Being bright, it loses a much larger
fraction of its CCD observations to AGIS: 879 rows over 89 transits, of which only 558
rows over **63 transits** survive `used_by_agis_al` (MJD 57042.4 – 58840.0, 4.92 yr).
Twenty-six transits vanish entirely. Whether that rejection pattern is uncorrelated with
the orbit is exactly the kind of thing to check before believing a result on
pre-release data.

Both are brighter and better characterised than most of the remaining pre-released
sources, which run down to G ≈ 20 and include at least one quasar — targets chosen to
exercise the pipeline rather than to have orbits fitted to them.

## [Where these files came from](@id dr4-prerelease-votable)

You do not need this section to follow the tutorial — it documents how the three CSVs
were derived from the official VOTABLE, so the reduction is reproducible. We expect the
eventual DR4 release to be reachable through a friendlier query interface, at which point
this step should disappear.

The pre-release VOTABLE stores **one row per transit**, with several columns holding
*arrays* of 10 values — the SM sample followed by AF1–AF9. `obs_time_tcb`,
`scan_pos_angle`, `centroid_pos_al`, `centroid_pos_error_al`, `ipd_error_al`,
`sub_pixel_coord` and `used_by_agis_al` are all array-valued, while `parallax_factor_al`,
`g_mag`, `ra0` and `dec0` are per-transit scalars.

`reduce_dr4_transits` reads that form as it is, once you have selected the rows of one
source. The CSVs on this page hold the same data as a flat table with one row per CCD
observation, made as follows:

1. Select the rows for your `source_id`.
2. Flatten the array-valued columns, broadcasting the per-transit scalars across the
   10 CCD entries. Drop any CCD entry where a required quantity is masked.
3. Convert the time: `obs_time_tcb` is in **nanoseconds since JD 2455197.5 (TCB)**, so
   `jd = 2455197.5 + obs_time_tcb / 1e9 / 86400` and `mjd = jd - 2400000.5`.
   (Note this differs from the Gaia BH3 paper's published table, where the equivalent
   column is already in days.)
4. Set `outlier_flag = 0` where `used_by_agis_al` is true, else `1`.

That is the whole conversion. In particular there is **no angle unit conversion**:
`scan_pos_angle` is carried through in degrees exactly as the VOTABLE declares it
(`unit="deg"`), which is what `GaiaDR4AstromObs` ingests.

For Gaia-4 (`source_id` 1457486023639239296) this yields 1077 CCD observations over 109
transits, of which 824 are flagged as used by AGIS. The reference point for
`centroid_pos_al` is `ra0 = 209.506326888 deg`, `dec0 = 31.695499700 deg`; these values,
along with the per-file counts and the full conversion, are recorded in the comment
header of each CSV.

!!! note "The full list of pre-released sources"
    The 12 pre-released sources are `2237987199365376`, `2309425390592896`,
    `10973744521070720`, `20694084440761600`, `60730287810150016`, `435469040545191680`,
    `1457486023639239296` (Gaia-4), `1663617687609809280`, `3926186255616949504`,
    `3937211745905473024` (HD 114762), `4181040337841125632` and `4318465066420528000`
    (Gaia BH3).

    `docs/src/astrom.dat` is the separate table published alongside the Gaia BH3 paper,
    already in the flat one-row-per-CCD-observation form rather than the array-valued
    pre-release form. The two agree where they overlap: for a shared `transit_id`, the
    paper table's scan angles reproduce the pre-release `scan_pos_angle` to five
    significant figures — both in degrees.
    Re-basing that example onto the pre-release file has not been done.
