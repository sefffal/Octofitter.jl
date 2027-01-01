# [Detection Limits](@id detection-limits)

This guide shows how to calculate detection limits, in mass, or in photometry, as a function of orbital parameters for different combinations of data.

There are a few use cases for this:

* Mass limit vs semi-major axis given one or more images and/or contrast curves
* Mass limit vs semi-major axis given an RV non-detection
* Mass limit vs semi-major axis given Gaia DR4 epoch astrometry
* Any combination of the above

The recipe is the same in every case: build a model in which the companion's *brightness* is derived from its **mass** through an evolutionary model, fit the data, and read off which masses survive.

!!! note "About the target and the data on this page"
    The star is HIP 93185 (HD 176377), a solar-type dwarf 24 pc away. We chose it because
    Gaia DR4 sees **no** companion: a single star explains its epoch astrometry down to the
    measurement noise, and its Hipparcos position agrees with Gaia's motion. The absolute
    astrometry below is real.

    The L′ contrast image is the example from [Fitting Images](@ref fit-images). It is a
    stand-in, not a real observation of this star, and so is the age of 300 Myr we give the
    star to go with it.

```@example 1
using Octofitter
using OctofitterImages
using Distributions
using AstroImages
using CairoMakie
using PairPlots
using Statistics
using Parquet2   # reads the HipTyc catalogue
using Pigeons
```


## Photometry Model

We will need to decide on an atmosphere model to map image intensities into mass. Here we use the Sonora Bobcat cooling and atmosphere models which will be auto-downloaded by Octofitter:
```@example 1
const cooling_tracks = Octofitter.sonora_cooling_interpolator()
const sonora_temp_mass_L = Octofitter.sonora_photometry_interpolator(:Keck_L′)
```

!!! warning "Masses are in solar masses"
    There is a single mass unit throughout, M⊙, and these interpolators take M⊙ by
    default. `mjup` is a plain multiplicative constant, so a Jupiter-mass threshold is
    written `10mjup`, **not** `10` — a bare `10` means ten solar masses, which lands off
    the end of the grid and quietly returns `NaN`. Pass `mass_unit=:Mjup` to the
    constructors if you would rather keep a script in Jupiter masses.

## Gaia DR4 and Hipparcos Data

We start with a model that only includes absolute astrometry: Gaia DR4 epoch astrometry, and
the star's Hipparcos position from the HipTyc Catalogue
([doi:10.5281/zenodo.25732223](https://doi.org/10.5281/zenodo.25732223), CC BY-NC 4.0). The [Gaia DR4](@ref fit-dr4) and
[Hipparcos and Tycho-2](@ref hiptyc) tutorials explain how to get both for your own star.

```@example 1
gaia_id = 2041085973668754176   # HIP 93185
include(joinpath(@__DIR__, "data", "tutorial-data.jl")) # hide
# For your own star: ccd = read_dr4_epoch_astrometry("your-download.csv")
ccd = tutorial_dr4(gaia_id)
transits = reduce_dr4_transits(ccd)
hiptyc = hiptyc_row(93185)   # downloads the HipTyc catalogue file (120 MB) the first time
(; hiptyc.early_epoch_use, hiptyc.chi2_dpm_g_hg)
```

The χ² of the difference between the star's Gaia proper motion and its mean motion since
Hipparcos has two degrees of freedom, so this value is unremarkable: a non-detection.

```@example 1
A = Body(
    name="A",
    variables=@variables begin
        mass = system.M_pri
        flux_G  = 1.0     # the host defines the contrast scale in each band
        flux_Hp = 1.0
    end
)

B = Body(
    name="B",
    about=A,
    variables=@variables begin
        mass = system.M_sec       # M⊙
        a ~ LogUniform(1, 65)
        e ~ Uniform(0,0.9)
        ω ~ Uniform(0,2pi)
        i ~ Sine()                # The Sine() distribution is defined by Octofitter
        Ω ~ Uniform(0,2pi)
        θ ~ Uniform(0,2pi)
        epoch = 57423.0
        flux_G  = 0.0             # dark to Gaia...
        flux_Hp = 0.0             # ...and to Hipparcos
    end
)

gaia_obs = GaiaDR4AstromObs(transits;
    target = Photocentre(:G), ref = Barycentre, name = "GaiaDR4", bp_rp = 0.76)
hip_obs = HipparcosLegacyObs(hiptyc; target = A, blends = (B,), ref = Barycentre)
nothing # hide
```

Comparing positions 26 years apart needs a [full absolute frame](@ref dr4-absolute). We sample the
**star's** position and motion, which is what Gaia measures, and let [`AnchoredFrame`](@ref) derive
the barycentre's. That matters in a search for limits: a massive companion on a wide orbit moves
the barycentre far from the star, and sampling the barycentre directly mixes badly just there.

```@example 1
ra0, dec0 = first(transits.ra0), first(transits.dec0)   # DR4's reference point for this star

frame(variables) = AnchoredFrame(A;
    ref_epoch = 57936.375,              # J2017.5, the reference epoch of Gaia DR4
    window = extrema(transits.epoch),   # "motion" means the mean motion during DR4
    variables)

sys_astrom = System(
    name="limits_astrom",
    bodies=[A, B],
    observations=[gaia_obs, hip_obs],
    variables=frame(@variables begin
        M_pri ~ truncated(Normal(1.0, 0.05), lower=0.1, upper=3)    # M⊙
        M_sec ~ LogUniform(0.2mjup, 65mjup)                # M⊙ -- note the units!

        plx_A ~ Uniform(35, 50)
        Δra_A  ~ Normal(0, 1000)       # mas from the reference point
        Δdec_A ~ Normal(0, 1000)
        ra_A  = $ra0 + Δra_A / (3.6e6 * cosd($dec0))
        dec_A = $dec0 + Δdec_A / 3.6e6
        # Wide priors on the star's proper motion: the data constrain these.
        pmra_A  ~ Uniform(-44, 156)
        pmdec_A ~ Uniform(94, 294)
        rv_A = $(1e3 * hiptyc.rv_used)   # m/s
    end)
)
model_astrom = Octofitter.LogDensityModel(sys_astrom)
```

Sample:
```@example 1
init_astrom = initialize!(model_astrom)
chain_astrom, pt = octofit_pigeons(model_astrom, n_chains=32, n_chains_variational=0, variational=nothing, explorer=SliceSampler(), n_rounds=11)
nothing # hide
```

Plot the marginal mass vs. semi-major axis posterior with contours using PairPlots.jl. Note that `B_mass` is in solar masses, so we convert for the plot:
```@example 1
pairplot(
    PairPlots.Series(
        (;
            sma=log10.(chain_astrom[:B_a][:],),
            mass=log10.(chain_astrom[:B_mass][:] ./ mjup),
        ),
        label="DR4 + Hipparcos",
        color=Makie.wong_colors()[1],
    )=>(
        PairPlots.Scatter(markersize=3,alpha=0.35),
        PairPlots.Contour(sigmas=[1,3]),
        PairPlots.MarginStepHist(),
    ),
    labels=Dict(
        :sma=>"log₁₀ Semi-major axis [au]",
        :mass=>"log₁₀ Mass [Mⱼᵤₚ]"
    )
)
```

The empty corner is what the data rule out. As a number, here is the mass below which 95% of
the posterior lies, in bins of semi-major axis:

```@example 1
upper_limits(chain) = map([(1,4), (4,16), (16,32), (32,65)]) do (lo, hi)
    inbin = lo .<= vec(chain[:B_a]) .< hi
    (; a_au="$(lo)–$(hi)", draws=count(inbin),
       mass95_mjup=round(quantile(vec(chain[:B_mass])[inbin] ./ mjup, 0.95), sigdigits=2))
end
DataFrame(upper_limits(chain_astrom))
```

Within 16 AU, Gaia rules out planets heavier than Jupiter. Further out, the orbit takes much longer than
Gaia's five years, and its pull looks like a constant proper motion. The Hipparcos position
then helps, because a star that is being pulled does not keep the same proper motion for 26 years.

!!! note "Limits depend on the mass prior"
    This is a 95% credible limit under a log-uniform mass prior that starts at 0.2 M<sub>jup</sub>.
    Where the data say little, it mostly reflects the prior. For a limit that does not depend
    on it, inject companions and count how many are recovered: see
    [Detection Completeness Mapping](@ref completeness).


## Image Data

Now the same star, with an L′-band contrast image instead. This is where the flux/band unification pays off: the companion's brightness is a **body** variable, `flux_L`, derived from its mass — so the image constrains the mass directly.

```@example 1
download(
    "https://github.com/sefffal/Octofitter.jl/raw/main/docs/image-examples-1.fits",
    "image-examples-1.fits"
)
image = AstroImages.load("image-examples-1.fits").*2e-7 # units of contrast

# This example image has a planet in it. We want to show a non-detection, so we cover the
# planet with the patch of noise on the opposite side of the star.
pixels = collect(image)
planet = argmax(replace(pixels, NaN => -Inf))
opposite = reverse(pixels)
for I in CartesianIndices(pixels)
    if hypot(Tuple(I - planet)...) < 12
        image[I] = opposite[I]
    end
end

img_dat_table = Table([
     (image=AstroImages.recenter(image), platescale=4.0, epoch=57423.6),
])
nothing # hide
```

```@example 1
B_img = Body(
    name="B",
    about=A,
    variables=@variables begin
        mass = system.M_sec

        # Calculate companion temperature from the cooling track and its mass
        tempK = $cooling_tracks(system.age, mass)
        # Calculate absolute magnitude
        abs_mag_L = $sonora_temp_mass_L(tempK, mass)
        # Deal with out-of-grid values by clamping to grid max and min.
        # NB: the threshold is `10mjup`, not `10` -- masses are in M⊙.
        abs_mag_L′ = if isfinite(abs_mag_L)
            abs_mag_L
        elseif mass > 10mjup
            8.2 # jump to absurdly bright
        else
            25.0 # jump to absurdly dim
        end
        # Apparent magnitude at the system's distance, relative to the star's
        rel_mag_L = abs_mag_L′ + 5log10(1000/system.plx_A) - 5 - system.star_mag_L
        # Convert to contrast -- the same units as the image. This
        # 10^(-0.4 Δmag) step is what makes `flux_L` a *linear* flux.
        flux_L = 10.0^(rel_mag_L/-2.5)

        a ~ LogUniform(1, 65)
        e ~ Uniform(0,0.9)
        ω ~ Uniform(0,2pi)
        i ~ Sine()
        Ω ~ Uniform(0,2pi)
        θ ~ Uniform(0,2pi)
        epoch = 57423.6
        flux_G  = 0.0
        flux_Hp = 0.0
    end
)

image_data = ImageObs(
    img_dat_table,
    targets = (B_img,),
    ref     = A,
    band    = :L,
    name    = "imgdat-sim",
    variables=@variables begin
        # Optional parameters for marginalizing over instrument systematics:
        # Platescale uncertainty multiplier [could use: platescale ~ truncated(Normal(1, 0.01), lower=0)]
        platescale = 1.0
        # North angle offset in radians [could use: northangle ~ Normal(0, deg2rad(1))]
        northangle = 0.0
    end
)
nothing # hide
```



```@example 1
A_img = Body(
    name="A",
    variables=@variables begin
        mass = system.M_pri
    end
)

HD_img = System(
    name="limits_img",
    bodies=[A_img, B_img],
    observations=[image_data],
    variables=@variables begin
        # age ~ truncated(Normal(40, 15),lower=0, upper=200)
        age = 300                                          # Myr
        M_pri ~ truncated(Normal(1.0, 0.05), lower=0.1)    # M⊙
        # Mass of the secondary.
        # Make sure to pick only a mass range that is covered by your models.
        M_sec ~ LogUniform(0.55mjup, 65mjup)               # M⊙
        plx_A ~ truncated(Normal(41.7, 0.1), lower=0.1)
        plx = plx_A
        star_mag_L = 5.3                                   # the star's apparent L′ magnitude
    end
)
model_img = Octofitter.LogDensityModel(HD_img)
```

```@example 1
init_img = initialize!(model_img)
chain_img, pt = octofit_pigeons(model_img, n_chains=8, n_chains_variational=8, n_rounds=10)
nothing # hide
```

Plot mass vs. semi-major axis posterior:
```@example 1
vis_layers = (
    PairPlots.Contour(sigmas=[1,3]),
    PairPlots.MarginStepHist(),
)
pairplot(
    PairPlots.Series(
        (;
            sma=log10.(chain_astrom[:B_a][:],),
            mass=log10.(chain_astrom[:B_mass][:] ./ mjup),
        ),
        label="DR4 + Hipparcos",
        color=Makie.wong_colors()[1],
    )=>vis_layers,
    PairPlots.Series(
        (;
            sma=log10.(chain_img[:B_a][:],),
            mass=log10.(chain_img[:B_mass][:] ./ mjup),
        ),
        label="image",
        color=Makie.wong_colors()[2],
    )=>vis_layers,
    labels=Dict(
        :sma=>"log₁₀ Semi-major axis [au]",
        :mass=>"log₁₀ Mass [Mⱼᵤₚ]"
    )
)
```


## Image and absolute astrometry

Combining the two is just a matter of listing all the observations on the system. Observations are a flat list and each names its own references, so there is nothing else to wire up.

```@example 1
sys_both = System(
    name="limits_both",
    bodies=[A, B_img],
    observations=[image_data, gaia_obs, hip_obs],
    variables=frame(@variables begin
        age = 300                                          # Myr
        M_pri ~ truncated(Normal(1.0, 0.05), lower=0.1, upper=3)
        M_sec ~ LogUniform(0.55mjup, 65mjup)
        star_mag_L = 5.3

        plx_A ~ Uniform(35, 50)
        Δra_A  ~ Normal(0, 1000)
        Δdec_A ~ Normal(0, 1000)
        ra_A  = $ra0 + Δra_A / (3.6e6 * cosd($dec0))
        dec_A = $dec0 + Δdec_A / 3.6e6
        pmra_A  ~ Uniform(-44, 156)
        pmdec_A ~ Uniform(94, 294)
        rv_A = $(1e3 * hiptyc.rv_used)
    end)
)
model_both = Octofitter.LogDensityModel(sys_both)

init_both = initialize!(model_both)
chain_both, pt = octofit_pigeons(model_both, n_chains=32, n_chains_variational=0, variational=nothing, explorer=SliceSampler(), n_rounds=11)
nothing # hide
```

Compare all three posteriors to see limits. Close to the star the astrometry is the more sensitive, and on wide
orbits the image is. Together they leave only light companions. (The image limits stop at 0.55 M<sub>jup</sub>, where
the range of the evolutionary model ends.)
```@example 1
vis_layers = (
    PairPlots.Contour(sigmas=[1,3]),
    PairPlots.MarginStepHist(),
)
pairplot(
    PairPlots.Series(
        (;
            sma=log10.(chain_astrom[:B_a][:],),
            mass=log10.(chain_astrom[:B_mass][:] ./ mjup),
        ),
        label="DR4 + Hipparcos",
        color=Makie.wong_colors()[1],
    )=>vis_layers,
    PairPlots.Series(
        (;
            sma=log10.(chain_img[:B_a][:],),
            mass=log10.(chain_img[:B_mass][:] ./ mjup),
        ),
        label="image",
        color=Makie.wong_colors()[2],
    )=>vis_layers,
        PairPlots.Series(
        (;
            sma=log10.(chain_both[:B_a][:],),
            mass=log10.(chain_both[:B_mass][:] ./ mjup),
        ),
        label="both",
        color=Makie.wong_colors()[3],
    )=>vis_layers,
    labels=Dict(
        :sma=>"log₁₀ Semi-major axis [au]",
        :mass=>"log₁₀ Mass [Mⱼᵤₚ]"
    )
)
```

For a systematic version of this analysis — injecting companions on a grid of mass and separation and measuring what fraction are recovered — see [Detection Completeness Mapping](@ref completeness).
