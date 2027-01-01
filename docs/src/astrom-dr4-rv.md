# [Astrometry, Gaia DR4, and RV](@id astrom-dr4-rv)

This tutorial combines three kinds of data on one companion:

* **Gaia DR4 epoch astrometry** of the star ([tutorial](@ref fit-dr4)),
* **relative astrometry** of the companion from direct imaging,
* **radial velocities** of the star.

At the end we show how to add the star's [position in 1991 from Tycho-2](@ref astrom-dr4-rv-tycho).

The target is [HD 91312 A & B](https://arxiv.org/abs/2109.12124), an A star with a low-mass
stellar companion imaged by SCExAO/CHARIS. The discovery paper gives a dynamical mass of
0.337 (+0.042, −0.044) M⊙ and a semi-major axis of about 9.7 AU.

We will fit the same bodies to four different subsets of the data, and check that the answers
agree. This matters whenever absolute astrometry is involved, because it is prone to
systematic errors.

## The bodies

```@example 1
using Octofitter, Distributions, Random
using CairoMakie
using PairPlots
using Pigeons
using Statistics

gaia_id = 756291174721509376   # Gaia DR4 source_id of HD 91312
nothing # hide
```

**All masses are in solar masses**; `mjup` is a plain multiplicative constant. Every body
carries its own `mass`, and an orbit's total mass comes from the hierarchy.

```@example 1
A = Body(
    name="A",
    variables=@variables begin
        mass ~ truncated(Normal(1.61, 0.1), lower=0.1, upper=3)   # Msol
        flux_G  = 1.0    # the host sets the contrast scale
        flux_Hp = 1.0
    end
)

B = Body(
    name="B",
    about=A,
    variables=@variables begin
        mass ~ LogUniform(10mjup, 1000mjup)    # Msol
        a ~ LogUniform(1, 50)
        e ~ Uniform(0, 0.99)
        ω ~ Uniform(0, 2pi)
        i ~ Sine()                             # the Sine() distribution is defined by Octofitter
        Ω ~ Uniform(0, 2pi)
        # `θ` (position angle) + `epoch` is a phase parametrization the orbit
        # constructor understands directly.
        θ ~ Uniform(0, 2pi)
        epoch = 57936.375                      # J2017.5
        flux_G  = 0.0                          # dark to Gaia…
        flux_Hp = 0.0                          # …and to Hipparcos/Tycho
    end
)
nothing # hide
```

The `flux_*` lines are contrast ratios against the host. An unresolved companion that shines
pulls the photocentre towards itself, and hides part of the star's motion. An M dwarf beside an
A star contributes very little light, so we take it as dark. For a companion of similar
brightness, use a prior instead, such as `flux_G ~ Uniform(0, 1)`.

## Absolute astrometry

### Gaia DR4

The [Gaia DR4 tutorial](@ref fit-dr4) shows how to download the table, and explains the
functions that read and reduce it. Here we read the copy that ships with the documentation:

```@example 1
include(joinpath(@__DIR__, "data", "tutorial-data.jl")) # hide
# For your own star: ccd = read_dr4_epoch_astrometry("your-download.csv")
ccd = tutorial_dr4(gaia_id)
transits = reduce_dr4_transits(ccd)

gaia_obs = GaiaDR4AstromObs(
    transits,
    target = Photocentre(:G),
    ref    = Barycentre,
    name   = "GaiaDR4",
    bp_rp  = 0.27,       # Gaia BP − RP. G = 4.7: the calibration offsets of so bright a star depend on colour
)
```

### The frame

We give the system a [full absolute frame](@ref dr4-absolute), which describes the barycentre's
position and motion in the Gaia DR4 frame, and lets us add a position from another catalogue later.

The companion is massive, so the star is tens of milliarcseconds from the barycentre. Gaia
measures the star, not the barycentre. If we sampled the barycentre's position and motion
directly, every change to the orbit would need a matching change to the frame, and the sampler
would be very slow. [`AnchoredFrame`](@ref) lets us sample the **star's** own position and
motion instead, and derives the barycentre's from them ([more on this](@ref dr4-anchored)).
We will use the same block for several models, so we define it once:

```@example 1
ra0, dec0 = first(transits.ra0), first(transits.dec0)   # DR4's reference point for this star

absolute_frame = AnchoredFrame(A;
    ref_epoch = 57936.375,              # J2017.5, the reference epoch of Gaia DR4
    window = extrema(transits.epoch),   # "motion" means the mean motion during DR4
    variables = @variables begin
        plx_A ~ Uniform(20, 45)         # mas
        # The star's position, as mas offsets from the reference point
        Δra_A  ~ Normal(0, 1000)
        Δdec_A ~ Normal(0, 1000)
        ra_A  = $ra0 + Δra_A / (3.6e6 * cosd($dec0))
        dec_A = $dec0 + Δdec_A / 3.6e6
        pmra_A  ~ Uniform(-237, -37)    # mas/yr
        pmdec_A ~ Uniform(-98, 102)
        rv_A = 3260.0                   # m/s (Gaia DR4)
    end)
nothing # hide
```

!!! warning "Do not use the catalogue parallax or proper motion as a prior"
    Gaia's catalogue values come from the same measurements as the epoch astrometry, and were
    fitted without the companion. For this star the fit is poor: the leftover scatter is about
    2 mas, more than ten times the measurement error. Keep the priors wide.

### Model 1: absolute astrometry only

```@example 1
sys_abs = System(
    name="HD91312_abs",
    bodies=[A, B],
    observations=[gaia_obs],
    variables=absolute_frame
)
model_abs = Octofitter.LogDensityModel(sys_abs)
```

```@example 1
init_abs = initialize!(model_abs)
chain_abs, pt = octofit_pigeons(model_abs, n_rounds=12, n_chains=32, n_chains_variational=0, variational=nothing, explorer=SliceSampler())
octoplot(model_abs, chain_abs)
```

## Adding relative astrometry

Six epochs of relative astrometry (measured from direct images) from the
[discovery paper](https://arxiv.org/abs/2109.12124):

```@example 1
astrom_dat = Table(;
    epoch = [mjd("2016-12-15"), mjd("2017-03-12"), mjd("2017-03-13"), mjd("2018-02-08"), mjd("2018-11-28"), mjd("2018-12-15")],
    ra    = [133., 126., 127., 083., 058., 056.],
    dec   = [-174., -176., -172., -133., -122., -104.],
    σ_ra  = [07.0, 04.0, 04.0, 10.0, 10.0, 08.0],
    σ_dec = [07.0, 04.0, 04.0, 10.0, 20.0, 08.0],
    cor   = [0.2, 0.3, 0.1, 0.4, 0.3, 0.2]
)

astrom_obs = RelAstromObs(
    astrom_dat,
    target = B,          # the body the offsets are of
    ref    = A,          # …and the body they are measured against
    name = "SCExAO",
    variables = @variables begin
        # Fixed values for this example - could be free variables:
        jitter = 0        # mas [could use: jitter ~ Uniform(0, 10)]
        northangle = 0    # radians [could use: northangle ~ Normal(0, deg2rad(1))]
        platescale = 1    # relative [could use: platescale ~ truncated(Normal(1, 0.01), lower=0)]
    end
)
nothing # hide
```

### Model 2: absolute and relative astrometry

Observations are a flat list on the system. Each names what it is a measurement *of*
(`target`) and what it is measured *against* (`ref`), so adding one is just adding it to the
list:

```@example 1
sys_abs_rel = System(
    name="HD91312_abs_rel",
    bodies=[A, B],
    observations=[gaia_obs, astrom_obs],
    variables=absolute_frame
)
model_abs_rel = Octofitter.LogDensityModel(sys_abs_rel)
init_abs_rel = initialize!(model_abs_rel)
chain_abs_rel, pt = octofit_pigeons(model_abs_rel, n_rounds=12, n_chains=32, n_chains_variational=0, variational=nothing, explorer=SliceSampler())
octoplot(model_abs_rel, chain_abs_rel)
```

## Adding radial velocities

We now add three epochs of stellar RVs.

```@example 1
rv_dat_abs = Table(;
    epoch = [mjd("2008-05-01"), mjd("2010-02-15"), mjd("2016-03-01")],
    rv    = [1300, 700, -2700],
    σ_rv  = [150, 150, 150]
)

rvlike = RadialVelocityObs(
    rv_dat_abs,
    target = A,            # the star's own reflex motion…
    ref = Barycentre,      # …against the system barycentre
    name = "SOPHIE",
    variables = @variables begin
        jitter ~ truncated(Normal(10, 5), lower=0)  # m/s
        offset ~ Normal(0, 10_000)                  # m/s
    end
)
nothing # hide
```

`RadialVelocityObs` covers both cases: `target=A, ref=Barycentre` is the star's reflex motion
against the barycentre, and `target=B, ref=A` is a companion's velocity relative to its host.

### Model 3: everything

```@example 1
sys_all = System(
    name="HD91312_all",
    bodies=[A, B],
    observations=[gaia_obs, astrom_obs, rvlike],
    variables=absolute_frame
)
model_all = Octofitter.LogDensityModel(sys_all)
init_all = initialize!(model_all)
chain_all, pt = octofit_pigeons(model_all, n_rounds=12, n_chains=32, n_chains_variational=0, variational=nothing, explorer=SliceSampler())
octoplot(model_all, chain_all)
```

`octoplot` draws the sky plane, and one time series for each kind of data.

### Model 4: relative astrometry and RVs, without absolute astrometry

With no absolute astrometry there is no absolute frame to declare, so the system block shrinks
to `plx` alone. Now a parallax prior is needed. Gaia's epoch astrometry is not in this fit, so the prior may
come from its catalogue: 29.92 ± 0.15 mas in DR4. We use a wider one, because that value comes
from a fit that ignored the companion:

```@example 1
sys_rel_rv = System(
    name="HD91312_rel_rv",
    bodies=[A, B],
    observations=[astrom_obs, rvlike],
    variables=@variables begin
        plx ~ truncated(Normal(29.9, 1.0), lower=0)
    end
)
model_rel_rv = Octofitter.LogDensityModel(sys_rel_rv)
init_rel_rv = initialize!(model_rel_rv)
chain_rel_rv, pt = octofit_pigeons(model_rel_rv, n_rounds=11, n_chains=32, n_chains_variational=0, variational=nothing, explorer=SliceSampler())
octoplot(model_rel_rv, chain_rel_rv)
```

!!! tip "Observable-based priors"
    When data cover only a small part of an orbit, the priors on the orbital elements can bias
    the result. [`ObsPriorONeil2019`](@ref) is one remedy; see
    [Observable Priors](@ref obs-priors).

## Model comparison

```@example 1
q(v) = round.(quantile(vec(v), (0.16, 0.5, 0.84)), sigdigits=3)
chains = [
    "Gaia DR4 only" => chain_abs,
    "+ relative astrometry" => chain_abs_rel,
    "+ RV (everything)" => chain_all,
    "relative astrometry + RV" => chain_rel_rv,
]
DataFrame([(; data=k, mass_B=q(c["B_mass"]), a_au=q(c["B_a"]), e=q(c["B_e"]), i_deg=q(rad2deg.(c["B_i"]))) for (k, c) in chains])
```

```@example 1
columns(chain) = (; mass=vec(chain["B_mass"]), a=vec(chain["B_a"]), e=vec(chain["B_e"]), i=rad2deg.(vec(chain["B_i"])))
layers = (PairPlots.Contour(sigmas=[1, 2]), PairPlots.MarginDensity())
pairplot(
    (PairPlots.Series(columns(c), label=k, color=Makie.wong_colors()[j]) => layers
        for (j, (k, c)) in enumerate(chains))...,
    labels=Dict(:mass => "mass [M⊙]", :a => "a [AU]", :i => "i [°]"),
)
```

The three fits that include the images agree closely. Gaia alone gives a lower mass:

* **Gaia DR4 alone** sees the star accelerate strongly, but covers less than half an orbit. It
  cannot tell a closer companion from a heavier, more distant one, so mass and semi-major axis are
  both uncertain. Its mass, 0.15 (+0.07, −0.04) M⊙, is about 2σ below the joint result.
* **Relative astrometry** gives the separation, and with it the mass: about 0.29 M⊙.
* **Radial velocities** reach back to 2008 and settle the period. The joint fit gives
  0.31 ± 0.03 M⊙ at 10.0 AU, consistent with the discovery paper's 0.337 (+0.042, −0.044) M⊙ at
  about 9.7 AU.
* **Without Gaia**, the last model, the mass is four to five times less precise.

A 2σ difference can be chance, but this is exactly what the comparison is for. Before you publish
a result like this one, look for a cause. This star is very bright for Gaia (G = 4.7), where the
calibration is hardest, and we assumed that the companion gives no light at all.

!!! note "How long to sample"
    The three models with Gaia data use `n_rounds=12`. With 10 rounds the sampler had restarted at most
    once (the `restarts` column in its output), and the DR4-only mass came out
    a third too low. See [Samplers](@ref samplers).

And the full corner plot of the joint model:

```@example 1
octocorner(model_all, chain_all, small=true)
```

## [Adding a position from 1991](@id astrom-dr4-rv-tycho)

When the companion's period is longer than the five years of DR4, part of its pull looks like
proper motion. A position from 26 years earlier separates the two. The HipTyc Catalogue
([doi:10.5281/zenodo.25732223](https://doi.org/10.5281/zenodo.25732223), CC BY-NC 4.0) puts the
Hipparcos and Tycho-2 positions in Gaia's frame, with realistic errors:

```julia
using Parquet2
early_obs = legacy_early_epoch_obs(51658; target=A, blends=(B,), ref=Barycentre)   # HIP number
```

This follows the catalogue's advice on which measurement to use. HD 91312 is in the Hipparcos
catalogue, but Hipparcos saw it accelerate and did not publish a standard solution, so the
advice is Tycho-2. Add `early_obs` to the `observations` of any model above that has the
absolute frame. We don't run this step here because the Tycho-2 files are large (1.1 GB and
730 MB). See [Hipparcos and Tycho-2](@ref hiptyc).

We did run it while writing this page, with HipTyc v0.5. Added to the DR4-only model, the Tycho-2
position raises the mass from 0.15 (+0.07, −0.04) to 0.22 (+0.02, −0.03) M⊙. That is two to three times
more precise, and still below the joint result. Two kinds of orbit remain, near 9 AU and near 40 AU, and
telling them apart still takes the images or the radial velocities.
