# [Hipparcos and Tycho-2](@id fit-hipparcos)

The Hipparcos satellite measured star positions from late 1989 to 1993. That is 26 years before
the middle of Gaia DR4, which makes its data valuable for companions on long orbits. There are
two ways to use it:

* **[Together with Gaia DR4](@ref hiptyc)**: use the star's Hipparcos or Tycho-2 *position*,
  calibrated against Gaia, with [`HipparcosLegacyObs`](@ref) or [`TychoLegacyObs`](@ref).
* **[On its own](@ref hipparcos-iad)**: model the individual Hipparcos measurements, the
  intermediate astrometric data (IAD), with [`HipparcosIADObs`](@ref).

Don't use both for the same star in one model. They contain the same measurements.

## [An early position to go with Gaia DR4](@id hiptyc)

Hipparcos and Gaia do not share one reference frame, and some of the published errors are too small.
Compared directly, a Hipparcos and a Gaia position would show motion that is not there. The
**HipTyc Catalogue** (v0.5, [doi:10.5281/zenodo.25732223](https://doi.org/10.5281/zenodo.25732223),
CC BY-NC 4.0) corrects for this. For 117,955 Hipparcos and 2.5 million Tycho-2 entries it gives
the frame correction at the star's position, and calibrated errors, against Gaia DR4.

Download the files you need from its [release page](https://github.com/sefffal/HipTyc/releases/tag/v0.5).
For most stars that is `dr4_v0.5_hipparcos.parquet` (118 MB):

```julia
using Parquet2, DataFrames
hipparcos = DataFrame(Parquet2.Dataset("dr4_v0.5_hipparcos.parquet"); copycols=false)
row = hipparcos[findfirst(==(16537), hipparcos.hip), :]   # ϵ Eridani
```

The column `early_epoch_use` says which measurement to use for your star:

| `early_epoch_use` | Meaning | Observation |
|---|---|---|
| `"hipparcos"` | Hipparcos published a standard single-star solution | [`HipparcosLegacyObs`](@ref) |
| `"tycho2"` | It did not, for instance because it saw the star accelerate; use the Tycho-2 position | [`TychoLegacyObs`](@ref) |
| `"none"` | Neither is usable | |

A `HipparcosLegacyObs` needs only the row:

```julia
hip_obs = HipparcosLegacyObs(row; target=A, blends=(b,), ref=Barycentre)
```

A Tycho-2 position is an average over every time the satellite's star mapper crossed the star.
`TychoLegacyObs` averages the model in the same way, so it also needs the star's *scan design*.
For a star in the Hipparcos catalogue:

```julia
tycho2    = DataFrame(Parquet2.Dataset("dr4_v0.5_tycho2.parquet"); copycols=false)       # 1.1 GB
designs   = DataFrame(Parquet2.Dataset("v1/tycho2_design.parquet"); copycols=false)       # from tycho2_scan_design_v1.tar
crossings = DataFrame(Parquet2.Dataset("v1/hip_transits.parquet"); copycols=false)        # the same

tyc_row  = tycho2[findfirst(==(row.tyc_recommended), tycho2.tyc), :]
design   = designs[findfirst(==(tyc_row.tyc), designs.tyc), :]
transits = crossings[crossings.hip .== design.hip, :]
tyc_obs  = TychoLegacyObs(tyc_row; design, transits, target=A, blends=(b,), ref=Barycentre)
```

[`legacy_early_epoch_obs`](@ref) reads `early_epoch_use` and picks between the two. For a star
that is only in Tycho-2, make `transits` with [`tycho_scan_passes`](@ref).

The system block needs a [full absolute frame](@ref dr4-absolute). Two tutorials show complete
models: [RV, DR4 and Hipparcos](@ref fit-rv-dr4) uses a Hipparcos position, and
[Astrometry, DR4, and RV](@ref astrom-dr4-rv) a Tycho-2 one.

!!! warning "Gaia must enter only once"
    HipTyc also lists the long-term proper motion between Hipparcos and Gaia, and its
    difference from Gaia's own. Those columns contain Gaia's catalogue solution, so do not
    combine them with Gaia epoch astrometry. The two observations above read only the
    Hipparcos or Tycho-2 side.

## [Hipparcos on its own](@id hipparcos-iad)

The rest of this page models the individual Hipparcos measurements. The first example
reproduces the catalog values of position, parallax, and proper motion. The second uses
Hipparcos to constrain the mass of a directly imaged planet.

### The frame offset block

Hipparcos IAD fits allow you to specify variables for the 5 parameter solutions. This lets you marginalize over Hipparcos IAD reference frame systematics if you're combining this data with other absolute astrometry. If you only have Hipparcos IAD absolute astrometry, you can just set these to zero or forward the system reference frame ones (like `plx`):

| Variable | Meaning | Default |
|---|---|---|
| `iad_Δra`, `iad_Δdec` | offset from the catalog position, mas | `~ Uniform(-1000, 1000)` |
| `iad_Δpmra`, `iad_Δpmdec` | offset from the catalog proper motion, mas/yr | `~ Uniform(-1000, 1000)` |
| `iad_Δplx` | offset from the system's `plx`, mas | `= 0.0` |
| `iad_pmra`, `iad_pmdec` | catalog proper motion **plus** the offset | derived |
| `hip_iad_jitter` | excess per-transit dispersion, added in quadrature | `~ LogUniform(0.001, 100)` |


### Reproduce Catalog Values

This is the so-called "Nielsen" test from Nielsen et al (2020) and shown in the Orbitize! docs. It re-fits the IAD to get back the original Hipparcos 5-parameter solution as a test.

We start with a model that contains only the star itself — a single body and no orbits.
A lone body simply *is* the system barycentre, so the only thing the model can do is fit
the star's parallax and proper motion (the "straight-line", five-parameter sky path).

```@example 1
using Octofitter
using Distributions
using CairoMakie
using Pigeons

A = Body(
    name="A",
    variables=@variables begin
        mass = 1.0   # host mass is not important for this example
    end
)


hip_obs = Octofitter.HipparcosIADObs(
    hip_id=21547,
    target=A,
    blends=(),
    ref=Barycentre,
    renormalize=true, # default: true
)

sys = System(
    name="c_Eri_straight_line",
    bodies=[A,],
    observations=[hip_obs],
    variables=@variables begin
        plx ~ Uniform(10, 100)
    end
)

model = Octofitter.LogDensityModel(sys)
```




We can now sample from the model using parallel tempering. This should only take about 15 seconds.
```@example 1
init_chain = initialize!(model)
chain, pt = octofit_pigeons(model, n_rounds=7)
chain
```

Plot the a sample from the posterior:
```@example 1
Octofitter.hipparcosplot(model, chain)
```

We now visualize the model fit compared to the Hipparcos catalog values. The parallax is
compared directly; the position and proper motion are compared through the frame offsets,
which should recover zero offset and the catalog proper motion respectively:

```@example 1
using LinearAlgebra, StatsBase

# The catalog five-parameter solution this fit should reproduce.
hip_sol = hip_obs.hip_sol

comparisons = (
    (; prop=:plx,                      μ=hip_sol.plx,    σ=hip_sol.e_plx,  label="plx [mas]"),
    (; prop=:Hipparcos_IAD_iad_Δra,    μ=0.0,            σ=hip_sol.e_ra,   label="Δα⋆ [mas]"),
    (; prop=:Hipparcos_IAD_iad_Δdec,   μ=0.0,            σ=hip_sol.e_de,   label="Δδ [mas]"),
    (; prop=:Hipparcos_IAD_iad_pmra,   μ=hip_sol.pm_ra,  σ=hip_sol.e_pmra, label="μα⋆ [mas/yr]"),
    (; prop=:Hipparcos_IAD_iad_pmdec,  μ=hip_sol.pm_de,  σ=hip_sol.e_pmde, label="μδ [mas/yr]"),
)

fig = Figure(size=(1080, 720))
ax = nothing
j = i = 1
for prop in comparisons
    global i, j, ax, chain
    ax = Axis(fig[j, i], xlabel=prop.label)
    i += 1
    if i > 3
        j += 1
        i = 1
    end
    n = Normal(prop.μ, prop.σ)
    n0, n1 = quantile.(n, (1e-4, 1 - 1e-4))
    nxs = range(n0, n1, length=200)
    h = fit(Histogram, chain[prop.prop][:], nbins=55)
    h = normalize(h, mode=:pdf)
    barplot!(ax, (h.edges[1][1:end-1] .+ h.edges[1][2:end]) ./ 2, h.weights,
             gap=0, color=:red, label="posterior")
    lines!(ax, nxs, pdf.(n, nxs), label="Hipparcos Catalog", color=:black, linewidth=2)
end
Legend(fig[i-1, j+1], ax, tellwidth=false)
fig
```

Every panel should sit on top of the catalog curve. A 500-sample run of this model recovers
HIP 21547's published five-parameter solution to well within 1σ on all five:

| | posterior | Hipparcos catalog |
|---|---|---|
| `plx` [mas] | 33.99 ± 0.36 | 33.98 ± 0.34 |
| `iad_Δra` [mas] | −0.00 ± 0.28 | 0 ± 0.29 |
| `iad_Δdec` [mas] | 0.01 ± 0.19 | 0 ± 0.19 |
| `iad_pmra` [mas/yr] | 44.21 ± 0.33 | 44.22 ± 0.34 |
| `iad_pmdec` [mas/yr] | −64.39 ± 0.26 | −64.39 ± 0.27 |

!!! note
    `HipparcosIADObs` defaults to `recalibrate=false`, so it reproduces the
    published catalog data as-is. `recalibrate=true` applies the recalibration of
    Brandt, Michalik & Brandt (+0.140 mas on the residuals, 2.25 mas of extra dispersion).

### Constrain Planet Mass

We now allow the planet to have a non-zero mass and a free orbit. We start by specifying
relative astrometry data on the planet, collated by Jason Wang and co. on
[whereistheplanet.com](http://whereistheplanet.com).

```@example 1
astrom_dat = Table(;
    epoch = [57009.1, 57052.1, 57053.1, 57054.3, 57266.4, 57332.2, 57374.2, 57376.2, 57415.0, 57649.4, 57652.4, 57739.1, 58068.3, 58442.2],
    sep   = [454.24, 451.81, 456.8, 461.5, 455.1, 452.88, 455.91, 455.01, 454.46, 454.81, 451.43, 449.39, 447.54, 434.22],
    σ_sep = [1.88, 2.06, 2.57, 23.9, 2.23, 5.41, 6.23, 3.03, 6.03, 2.02, 2.67, 2.15, 3.02, 2.01],
    pa    = [2.98835, 2.96723, 2.97038, 2.97404, 2.91994, 2.89934, 2.89131, 2.89184, 2.8962, 2.82394, 2.82272, 2.79357, 2.70927, 2.61171],
    σ_pa  = [0.00401426, 0.00453786, 0.00523599, 0.0523599, 0.00453786, 0.00994838, 0.00994838, 0.00750492, 0.00890118, 0.00453786, 0.00541052, 0.00471239, 0.00680678, 0.00401426]
)

astrom_obs = RelAstromObs(
    astrom_dat,
    target = :b,      # the body the measurement is *of*
    ref    = :A,      # …and the body it is measured *against*
    name = "VLT/SPHERE",
    variables = @variables begin
        # Fixed values for this example - could be free variables:
        jitter = 0        # mas [could use: jitter ~ Uniform(0, 10)]
        northangle = 0    # radians [could use: northangle ~ Normal(0, deg2rad(1))]
        platescale = 1    # relative [could use: platescale ~ truncated(Normal(1, 0.01), lower=0)]
    end
)
nothing # hide
```

We specify our full model.

```@example 1
A_mass = Body(
    name="A",
    variables=@variables begin
        mass ~ truncated(Normal(1.75, 0.05), lower=0.03)   # Msol
    end
)

planet_b_mass = Body(
    name="b",
    about=A_mass,
    variables=@variables begin
        mass ~ LogUniform(0.1mjup, 100mjup)  # Msol (mjup is a constant, not a unit system)
        a ~ truncated(Normal(10, 1), lower=0.1)
        e ~ Uniform(0, 0.99)
        ω ~ Uniform(0, 2pi)
        i ~ Sine()
        Ω ~ Uniform(0, 2pi)
        θ ~ Uniform(0, 2pi)
        epoch = 58442.2
    end
)

hip_obs_mass = Octofitter.HipparcosIADObs(
    hip_id=21547,
    target=A_mass,
    blends=(planet_b_mass,),
    ref=Barycentre,
)

sys_mass = System(
    name="cEri",
    bodies=[A_mass, planet_b_mass],
    observations=[hip_obs_mass, astrom_obs],
    variables=@variables begin
        plx ~ Uniform(20, 40)
    end
)

model = Octofitter.LogDensityModel(sys_mass)
```

Initialize the starting points, and confirm the data are entered correctly:
```@example 1
init_chain = initialize!(model, (;
    plx = 34.0,
    observations = (;
        Hipparcos_IAD = (;
            iad_Δra = 0.0,
            iad_Δdec = 0.0,
            iad_Δpmra = 0.0,
            iad_Δpmdec = 0.0,
        ),
    ),
))
```

Now we sample:
```@example 1
chain, pt = octofit_pigeons(model, n_rounds=8, explorer=SliceSampler())
chain
```

```@example 1
octoplot(model, chain)
```

We see that we constrained both the orbit and the parallax. The mass is not strongly
constrained by Hipparcos alone; `chain["b_mass"]` is in solar masses, so divide by `mjup`
to read it in Jupiter masses:

```@example 1
using StatsBase
mass_mjup = chain["b_mass"][:] ./ mjup
println("b mass [Mjup]: ", round.(quantile(mass_mjup, (0.16, 0.5, 0.84)), digits=2))
```

## See Also

- [Gaia DR4 Epoch Astrometry](@ref fit-dr4)
- [Fit RV, Gaia DR4, and Hipparcos](@ref fit-rv-dr4)
- [Astrometry, Gaia DR4, and RV](@ref astrom-dr4-rv)
