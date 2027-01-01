# [Fit RV, Gaia DR4, and Hipparcos](@id fit-rv-dr4)

In this example we fit a planet orbiting the star $\epsilon$ Eridani to three kinds of data at
once: radial velocities, [Gaia DR4 epoch astrometry](@ref fit-dr4), and the star's Hipparcos
position. We will use some of the radial velocity data collated in
[Mawet et al. 2019](https://iopscience.iop.org/article/10.3847/1538-3881/aaef8a).

Each covers what the others miss:

* **Radial velocities** give the period, the phase, and the *minimum* mass.
* **DR4 epoch astrometry** measures the star's motion on the sky for five years. That gives
  the inclination and the orbit's orientation, and so the true mass.
* **The Hipparcos position**, from 1991, constrains the star's long-term motion over 26 years.
  Gaia alone sees less than one orbit of this 7 year planet, so part of the planet's pull can
  pass for proper motion. At the [end of the page](@ref fit-rv-dr4-what-hipparcos-adds) we test
  how much this matters here.

!!! note
    The public RV archive loaders and the marginalized RV likelihood are supplied by the extension package OctofitterRadialVelocity.
    Install it with `pkg> add OctofitterRadialVelocity` — see [Installation](@ref install).

```@example 1
using Octofitter, OctofitterRadialVelocity, Distributions, CairoMakie, PairPlots
using Parquet2   # reads the HipTyc catalogue
using Pigeons
using Statistics

gaia_id = 5164707970261890560   # Gaia DR4 source_id of ϵ Eridani
hip_id  = 16537
nothing # hide
```

## The bodies

The host is an ordinary body, with a mass and, because Gaia and Hipparcos see a
*photocentre*, a flux in each of their bands. Setting the host's flux to 1 makes
every other body's flux a contrast ratio. Dark companions get 0.

```@example 1
A = Body(
    name="A",
    variables=@variables begin
        mass ~ truncated(Normal(0.82, 0.02), lower=0.5, upper=1.5) # M⊙ (Baines & Armstrong 2011)
        flux_G  = 1.0   # Gaia G
        flux_Hp = 1.0   # Hipparcos Hp
    end
)

b = Body(
    name="b",
    about=A,
    variables=@variables begin
        # For speed of example, we are fitting a circular orbit only.
        e = 0
        ω = 0.0
        mass ~ Uniform(0, 3mjup)      # M⊙; `mjup` is a plain multiplicative constant
        a ~ Uniform(3, 10)            # AU
        i ~ Sine()
        Ω ~ Uniform(0, 2pi)
        # Phase: the mean anomaly at a reference epoch.
        M0 ~ Uniform(0, 2pi)
        epoch = 58849.0
        flux_G  = 0.0   # dark to Gaia and Hipparcos
        flux_Hp = 0.0
    end
)
nothing # hide
```

## Radial velocities

We load data from one RV instrument, and use `MarginalizedRVObs` instead of
[`RadialVelocityObs`](@ref) to analytically marginalize out the instrument's velocity zero
point, saving one parameter.

```@example 1
hires_data = OctofitterRadialVelocity.HIRES_rvs("HD22049")
rvlike_hires = MarginalizedRVObs(
    hires_data;
    target=A, ref=Barycentre,   # the star's reflex motion against the barycentre
    name="HIRES",
    variables=@variables begin
        jitter ~ LogUniform(0.1, 100) # m/s
    end
)
nothing # hide
```

!!! warning "No offset or jitter is added for you"
    With `MarginalizedRVObs` the offset is integrated out analytically (and declaring one is
    an error), but the `jitter` line above is required. Without it the model fits with no
    white-noise term at all.

## Gaia DR4 epoch astrometry

The [Gaia DR4 tutorial](@ref fit-dr4) shows how to download this table and explains the two
functions used to read and reduce it. Here we read the copy that ships with the documentation:

```@example 1
include(joinpath(@__DIR__, "data", "tutorial-data.jl")) # hide
# For your own star: ccd = read_dr4_epoch_astrometry("your-download.csv")
ccd = tutorial_dr4(gaia_id)
transits = reduce_dr4_transits(ccd)

unique((; r.fov, amplitude_mas = hypot(r.subpixel_sin_ref, r.subpixel_cos_ref)) for r in transits)
```

At G = 3.5 this star saturates Gaia's detectors, and it is a good example of why the
calibration terms exist. The numbers above are the amplitudes of the periodic error that
`reduce_dr4_transits` found and removed in each field of view. The planet moves the star by
about 1.5 mas.

```@example 1
gaia_obs = GaiaDR4AstromObs(
    transits,
    target = Photocentre(:G),
    ref    = Barycentre,
    name   = "GaiaDR4",
    bp_rp  = 1.13,   # Gaia BP − RP: the prior on the field-of-view offsets depends on colour
)
```

We gave no `variables`, so the observation defines its own: a jitter and the
[calibration terms](@ref dr4-calibration).

## [The Hipparcos position](@id fit-rv-dr4-hipparcos)

A Hipparcos position can only be compared with a Gaia one after both have been put in the same
reference frame, with realistic errors. The HipTyc Catalogue
([doi:10.5281/zenodo.25732223](https://doi.org/10.5281/zenodo.25732223), CC BY-NC 4.0) does that for
Hipparcos and Tycho-2 against Gaia DR4. Give Octofitter the star's HIP number, and it looks the
star up. The first time, it asks to download the catalogue file (120 MB). See
[Hipparcos and Tycho-2](@ref hiptyc) for the details.

```@example 1
hiptyc = hiptyc_row(hip_id)
hip_obs = HipparcosLegacyObs(hiptyc; target=A, blends=(b,), ref=Barycentre)
```

!!! warning "Gaia must enter only once"
    HipTyc also lists proper-motion differences between Hipparcos and Gaia. Do not
    fit those together with the epoch astrometry: they contain the Gaia catalogue solution,
    which was computed from the same measurements. `HipparcosLegacyObs` uses only the
    Hipparcos side.

## The system

Comparing positions taken 26 years apart needs a **full absolute frame**: `plx`, `ra`,
`dec`, `pmra`, `pmdec`, `rv` and `ref_epoch` must all be declared together in the
system block. They describe the system's barycentre in the Gaia DR4 frame.

```@example 1
ra0, dec0 = first(transits.ra0), first(transits.dec0)   # DR4's reference point for this star

sys = System(
    name="ϵEri",
    bodies=[A, b],
    observations=[gaia_obs, hip_obs, rvlike_hires],
    variables=@variables begin
        plx ~ Uniform(300, 320)             # mas
        # The barycentre's position, as mas offsets from the reference point
        Δra_mas  ~ Normal(0, 100)
        Δdec_mas ~ Normal(0, 100)
        ra  = $ra0 + Δra_mas / (3.6e6 * cosd($dec0))
        dec = $dec0 + Δdec_mas / 3.6e6
        # Wide: the data determine the proper motion.
        pmra  ~ Uniform(-1075, -875)        # mas/yr
        pmdec ~ Uniform(-80, 120)
        rv = $(1e3 * hiptyc.rv_used)        # m/s
        ref_epoch = 57936.375               # J2017.5, the reference epoch of Gaia DR4
    end
)
model = Octofitter.LogDensityModel(sys)
```

!!! note "Why the radial velocity is needed"
    This star is 3.2 pc away. As it approaches or recedes, its proper motion changes, even
    with no planet at all. HipTyc lists the literature value of the barycentre's velocity
    (`rv_used`, 16.4 km/s) and its effect: `persp_dra` says that leaving it out would misplace the
    Hipparcos position by 3.5 mas, more than twice the size of the planet's effect on the star.

!!! warning "Do not use the catalogue proper motion or parallax as a prior"
    Gaia's catalogue values come from the same measurements as the epoch astrometry, and they
    already contain part of the planet's signal.

!!! tip "Interpolating fitted values into a model"
    `rv = $(1e3 * hiptyc.rv_used)` uses `$` interpolation, which splices a value computed
    outside the model into a **derived** (`=`) variable. Prior (`~`) lines are
    evaluated in your own scope already, so they take plain expressions, and `$` on a
    `~` line is a syntax error.

## Sampling

Find good starting points and check them against the data:
```@example 1
init_chain = initialize!(model)
octoplot(model, init_chain)
```

```@example 1
results, pt = octofit_pigeons(model, n_rounds=10, n_chains=32, n_chains_variational=0, variational=nothing, explorer=SliceSampler());
nothing # hide
```

[`octoplot`](@ref) derives its panels from the model, so the sky orbit, the RV time series, its
phase-folded panel, and Gaia's along-scan positions all appear without being asked for:
```@example 1
octoplot(model, results)
```

[`rvplot`](@ref) is the complementary view. Where `octoplot` draws many samples
from the posterior — one RV curve per draw, each carrying its own instrument
offsets, with the measurements left exactly as reported — `rvplot` renders a
**single** draw, which is what lets it put every instrument back on one axis:
```@example 1
rvplot(model, results)
```

And a corner plot:
```@example 1
octocorner(model, results, small=true)
```

```@example 1
q(v) = round.(quantile(vec(v), (0.16, 0.5, 0.84)), sigdigits=3)
period_yr = sqrt.(results["b_a"].^3 ./ (results["A_mass"] .+ results["b_mass"]))
(; mass_mjup = q(results["b_mass"] ./ mjup), period_yr = q(period_yr), i_deg = q(rad2deg.(results["b_i"])))
```

The planet's true mass is 1.20 ± 0.05 M<sub>jup</sub>, on an orbit of 7.2 ± 0.2 years inclined by
34 ± 3°. [Thompson et al. 2025](https://arxiv.org/abs/2502.20561) found
0.98 ± 0.09 M<sub>jup</sub> from many more RV instruments and earlier astrometry, about 2σ below
ours. Don't read much into the difference. This example uses one RV instrument, assumes a
circular orbit, and treats the activity of this young star as uncorrelated noise, so its error
bars are too small. For a real analysis, add the other instruments, free `e` and `ω`, and consider a
[Gaussian process for the activity](@ref fit-rv-gp).

!!! note "Check that the sampler has converged"
    In the table that `octofit_pigeons` prints, look for a stable `log(Z₁/Z₀)`, a `min(α)` well above
    zero, and a `restarts` count above zero. Use about twice as many chains as the value of `Λ`.
    With 32 chains this model restarts about ten times in the last round. See
    [Samplers](@ref samplers).

## [What Hipparcos adds](@id fit-rv-dr4-what-hipparcos-adds)

To see what each dataset contributes, fit the same bodies again with the Hipparcos position
left out. Everything else in the system block stays the same:

```@example 1
sys_nohip = System(
    name="ϵEri_nohip",
    bodies=[A, b],
    observations=[gaia_obs, rvlike_hires],
    variables=@variables begin
        plx ~ Uniform(300, 320)
        Δra_mas  ~ Normal(0, 100)
        Δdec_mas ~ Normal(0, 100)
        ra  = $ra0 + Δra_mas / (3.6e6 * cosd($dec0))
        dec = $dec0 + Δdec_mas / 3.6e6
        pmra  ~ Uniform(-1075, -875)
        pmdec ~ Uniform(-80, 120)
        rv = $(1e3 * hiptyc.rv_used)
        ref_epoch = 57936.375
    end
)
model_nohip = Octofitter.LogDensityModel(sys_nohip)
initialize!(model_nohip)
results_nohip, _ = octofit_pigeons(model_nohip, n_rounds=10, n_chains=32, n_chains_variational=0, variational=nothing, explorer=SliceSampler())

columns(chain) = (; mass=vec(chain["b_mass"]) ./ mjup, i=rad2deg.(vec(chain["b_i"])), pmra=vec(chain["pmra"]))
layers = (PairPlots.Contour(sigmas=[1, 2]), PairPlots.MarginDensity())
pairplot(
    PairPlots.Series(columns(results_nohip), label="RV + DR4", color=Makie.wong_colors()[1]) => layers,
    PairPlots.Series(columns(results), label="RV + DR4 + Hipparcos", color=Makie.wong_colors()[2]) => layers,
    labels=Dict(:mass => "mass [Mⱼᵤₚ]", :i => "inclination [°]", :pmra => "barycentre μα⋆ [mas/yr]"),
)
```

For this star the answer is: a little. The barycentre's proper motion is better determined, and
the mass and inclination hardly change. The radial velocities already fix the planet's period
and phase, so Gaia's five years are enough to separate orbit from proper motion. That the two fits agree is a
useful check in itself, since Hipparcos and Gaia are independent.

An early position matters more when there are few or no radial velocities, or when the period
is much longer than Gaia's five years. 
