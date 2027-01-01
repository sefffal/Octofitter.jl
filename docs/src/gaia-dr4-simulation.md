# [Simulating and Fitting Gaia DR4 Data](@id data-simulation-dr4)

This tutorial demonstrates how to use Octofitter to simulate Gaia DR4 data for a particular target. 

**Before reading this, take a look at the general [Generating and Fitting Simulated Data](@ref data-simulation) tutorial.**


----

Why simulate, when the real data are public? To answer questions such as: could I have seen
this planet? How well would its mass be measured? Is my result what I should expect?

To be as realistic as possible, we select a particular star, and take from its **real** DR4
table when Gaia looked at it, at which scan angles, and how precisely it measured. Then we
replace the measured positions with simulated ones.

> *"But wait, I just want to simulate a hypothetical planet, why do I have to pick a real star?"*

Gaia's sensitivity is far from uniform! If you're not sure what star to use, pick one with a
representative magnitude, colour, and position on the sky.

## Setup

```@example 1
using Octofitter, Distributions
using CairoMakie, PairPlots, Pigeons
using Statistics
```

## Scan geometry and noise from a real star

The [Gaia DR4 tutorial](@ref fit-dr4) shows how to download a star's table, and explains the
functions that read and reduce it. Here we read the copy that ships with the documentation:

```@example 1
include(joinpath(@__DIR__, "data", "tutorial-data.jl")) # hide
gaia_id = 5064625130502952704   # G = 7.0
# For your own star: ccd = read_dr4_epoch_astrometry("your-download.csv")
ccd = tutorial_dr4(gaia_id)
real_transits = reduce_dr4_transits(ccd)
length(real_transits)
```

The error bars in that table describe the scatter between the CCD observations of one transit.
They do not include what those observations share. For the noise of a whole transit, look at how
well a single star explains the data. (`five_parameter_fit` is the least-squares fit from the
[Gaia DR4 tutorial](@ref fit-dr4).)

```@example 1
single_star = five_parameter_fit(real_transits)
σ_transit = std(single_star.residuals)
(; median_quoted_error_mas = median(real_transits.centroid_pos_error_al), σ_transit)
```

!!! warning "Pick a star without a companion"
    This works because nothing is seen to move this star: its residuals are hardly larger than
    its error bars. In a star with a companion the residuals are mostly signal. Then add a
    typical excess of similar stars to the quoted errors instead.

Now build the table for the simulation. The simulated positions will be filled in below:

```@example 1
transits = Table(;
    epoch = real_transits.epoch,
    scan_pos_angle = real_transits.scan_pos_angle,          # degrees, as in the archive
    parallax_factor_al = real_transits.parallax_factor_al,
    centroid_pos_al = zeros(length(real_transits)),
    centroid_pos_error_al = fill(σ_transit, length(real_transits)),
)
nothing # hide
```

There is one row per transit. Don't simulate the individual CCD observations of a transit as if
they were independent measurements: they share the attitude error, and you would overstate how
much Gaia knows by up to a factor of three.

!!! note "A position without a DR4 star"
    To simulate a position on the sky where you have no table, or a planned observation,
    [`gaia_dr4_transit_template`](@ref) builds the same table from GOST, Gaia's scan-law
    forecast service. You supply the noise:

    ```julia
    transits = gaia_dr4_transit_template(; ra=42.0373, dec=-31.4235, σ_al=0.05, baseline=:dr4)
    ```

    A forecast lists every scheduled transit. Real data lose some to dead time and more to
    outlier rejection, so it is optimistic: for this star GOST
    forecasts 191 transits, and Gaia's solution used 148.

```@example 1
# The Gaia DR4 reference epoch, J2017.5.
ref_epoch_mjd = 57936.375

gaiaIADobs = GaiaDR4AstromObs(transits;
    target = Photocentre,
    ref = Barycentre,
    name = "GaiaDR4",
    variables=@variables begin
        astrometric_jitter ~ LogUniform(0.00001, 10) # mas
        ra_offset_mas  ~ Normal(0, 10000)
        dec_offset_mas ~ Normal(0, 10000)
        pmra ~ Uniform(-1000, 1000) # mas/yr
        pmdec ~  Uniform(-1000, 1000) # mas/yr
        ref_epoch = $ref_epoch_mjd
    end
)

nothing # hide
```

This table has no `fov` or `subpixel_…` columns, so the
[calibration terms](@ref dr4-calibration) of a fit to real data are off. The simulated data do
not contain those errors.

## Define the Model

Now, we define a model that incorporates this data. Bodies are model nodes in their own
right — the host star included — and every mass is in **solar masses**:

```@example 1
orbit_ref_epoch = mean(gaiaIADobs.table.epoch)

A = Body(
    name="A",
    variables=@variables begin
        mass = 1.0     # Msol
        flux = 1.0     # sets the flux scale the photocentre is weighted by
    end
)

b = Body(
    name="b",
    about=A,
    variables=@variables begin
        mass ~ LogUniform(0.01mjup, 1000mjup)   # Msol
        flux = 0.0                              # dark companion
        a ~ LogUniform(0.01, 100)
        e ~ Uniform(0, 0.99)
        ω ~ Uniform(0,2pi)
        i ~ Sine()
        Ω ~ Uniform(0,2pi)
        θ ~ Uniform(0,2pi)
        epoch = $orbit_ref_epoch
    end
)

sys = System(
    name="target_1",
    bodies=[A, b],
    observations=[gaiaIADobs],
    variables=@variables begin
        # Note: keep these physically plausible to prevent numerical errors
        plx ~ Uniform(0.01,100) # mas
    end
)
model = Octofitter.LogDensityModel(sys, verbosity=4)
```

A `Photocentre` target needs at least one body to declare a flux, so `A` carries
`flux = 1.0`; every other body's `flux` is then a contrast ratio against it. With
`b.flux = 0.0` the photocentre is exactly the host, which is the right model for a dark
companion.

## Simulating a Planet

Now we have defined our template model! Normally, we would just fit this...
Here, we will hook into Octofitter's simulation capabilities to generate a new model for us with a simulated planet.



## Generate Synthetic Data

We have two choices for generating simulated data:
1. Draw values from the priors
2. Specifying values manually

We will look at each.

### 1. Draw values from the priors

We can draw a value from the priors like so:
```@example 1
params_to_simulate = Octofitter.drawfrompriors(model.system)
```


### 2. Specifying values manually
We can also specify all values for the simulation manually. This process is a bit more involved. 


!!! warning
    Note that the output below is just an example, you must generate your own template from your model and modify it as needed. The exact structure is not garuanteed to be stable between versions of Octofitter.

Note the shape: system variables at the top level, then **`bodies`** — the host star
included — then `observations`.

```@example 1
params_to_simulate = (
    plx = 16.138978209522527,
    bodies = (
        A = (
            mass = 1.0,
            flux = 1.0,
        ),
        b = (
            mass = 10.0 * Octofitter.mjup,
            a = 2.0,
            e = 0.01,
            ω = 0.01,
            i = 0.01,
            Ω = 0.6,
            θ = 3.5226970272017826,
            epoch = orbit_ref_epoch,
            flux = 0.0,
        ),
    ),
    observations = (
        GaiaDR4 = (
            astrometric_jitter = 0.015590772157762368,
            ra_offset_mas = 0.05413791355838311,
            dec_offset_mas = 0.0889816167388366,
            pmra = 5.301074192615374,
            pmdec = -24.188882826919325,
            ref_epoch = 57936.375,
        ),
    ),
)
nothing # hide
```


## Generate synthetic system with simulated data

We will call `Octofitter.generate_from_params` to generate a model with new synthetic observations.
If you set `add_noise = true`, the generated data points will have scatter according to the `centroid_pos_error_al` specified above. 


```@example 1
sim_system = Octofitter.generate_from_params(model.system, params_to_simulate; add_noise=true)
sim_model = Octofitter.LogDensityModel(sim_system)
```


## Fit simulated data

Follow the usual flow documented elsewhere.

Find starting point for MCMC (via variational approximation)
```@example 1
init_chain = initialize!(sim_model)
octoplot(sim_model, init_chain)
```


Fit:
```@example 1
chain, pt = octofit_pigeons(sim_model, n_rounds=9)
```

!!! note "Why parallel tempering here"
    A single epoch-astrometry time series constrains the orbit only through the
    along-scan abscissa, and that leaves genuinely separated solutions — most
    conspicuously the ±180° ambiguity in Ω and the degeneracy between period and
    the fraction of an orbit the scan window covers. [`octofit_pigeons`](@ref) runs
    a ladder of tempered chains down to the prior, where those solutions merge, so
    replicas can move between them and each stays represented in the posterior.

    [`octofit`](@ref) will sample this model too and is considerably cheaper. If you
    use it, seed it with [`initialize!`](@ref) as above and run a few chains from
    different starting points, so a mode one chain missed shows up as disagreement
    rather than as false confidence.


```@example 1
octoplot(sim_model, chain)
```

`GaiaDR4AstromObs` declares one plot channel (the along-scan abscissa), so `octoplot` draws
the data, the modelled abscissae, a residual strip and a residual histogram automatically.
Restrict the [`PosteriorSeries`](@ref) to get the "one particular draw" version:

```@example 1
octoplot(Octofitter.PosteriorSeries(sim_model, chain; ii=[1]))
```

[`gaiastarplot`](@ref) shows that single draw in the sky plane instead — the reflex track
with each transit's along-scan residual re-projected along its own scan angle, which is
where the one-dimensional nature of a Gaia measurement becomes visible:

```@example 1
Octofitter.gaiastarplot(sim_model, chain, 1; ra=ccd.ra0[1], dec=ccd.dec0[1])
```

The faint ellipse in the corner is the **annual parallax ellipse** for this direction,
drawn the way a radio map carries its beam ellipse: not to scale, so it never competes
with the reflex track, but with the true shape and orientation. Read the track against
it — a wobble that runs along the ellipse's long axis is the one most easily confused
with a parallax error, and near the ecliptic the ellipse degenerates to a line, so a
one-dimensional scan geometry constrains far less than the picture suggests.

!!! note "Why `ra=`/`dec=` here"
    The ellipse needs the source's sky direction. This model, like most DR4 models,
    samples only `plx` at the system level and keeps the position and proper motion in
    the observation's variables as *offsets* — so there is no absolute `ra`/`dec` for
    `gaiastarplot` to find, and it draws the panel without the annotation rather than
    erroring. Pass `ra=`/`dec=` in degrees, or `gaia_id=` to look them up in DR3. A model
    that does declare a full absolute frame (`plx, ra, dec, pmra, pmdec, rv, ref_epoch`
    as system variables) gets the ellipse with no keyword at all.

Finally, compare the recovered orbit against the truth: rebuild the
`PlanetOrbits.System` for each draw with `construct_system` and plot the tracks directly,
which is what the sky panel does internally:

```@example 1
ts = range(minimum(transits.epoch), minimum(transits.epoch) + 4000, length=300)

fig = Figure(size=(500,500))
ax = Axis(fig[1,1], xlabel="Δα⋆ [mas]", ylabel="Δδ [mas]",
          aspect=DataAspect(), xreversed=true)

for i in rand(1:size(chain,1), 50)
    posys = construct_system(sim_model, chain, i)
    traj = orbitsolve(posys, ts)
    lines!(ax, [raoff(traj[k], :b, :A) for k in eachindex(ts)],
               [decoff(traj[k], :b, :A) for k in eachindex(ts)],
           color=(:black, 0.1))
end

# the true orbit, in red
true_sys = construct_system(sim_model, params_to_simulate)
true_traj = orbitsolve(true_sys, ts)
lines!(ax, [raoff(true_traj[k], :b, :A) for k in eachindex(ts)],
           [decoff(true_traj[k], :b, :A) for k in eachindex(ts)],
       color=:red, linewidth=3, label="truth")
scatter!(ax, [0], [0], color=:orange, markersize=12)
axislegend(ax)
fig
```

```@example 1
octocorner(sim_model, chain, small=true)
```

----

## [Fitting multiple bound sources](@id dr4-multi-source)

Everything above treats the system as **one** Gaia source. Gaia does not catalogue
systems, it catalogues *sources*: a resolved binary is two `source_id`s, two catalogue
entries, and two entirely separate tables of epoch astrometry, each with
its own scan geometry and its own noise. The physics behind them is one system.

This section builds one model that holds both stars of a wide binary, gives each its
own simulated DR4 series, and fits them together. Nothing here is new machinery: the
two stars are `Body`s like any other, `B` orbits `A` like any companion, and each
[`GaiaDR4AstromObs`](@ref) simply names the body its source *is*.

### Why one fit and not two

Fit each star on its own and each DR4 series gives you the same five numbers a Gaia
catalogue entry does — position, proper motion, parallax — plus, if you are lucky, a
**curvature**: the deviation from a straight line as the star swings about the
barycentre. One curvature on its own tells you almost nothing, because it measures
`G·m_companion / r²` and you know neither the companion's mass nor the three-dimensional
separation `r`.

Put both stars in one model and three things change:

* **The two curvatures are not independent.** They point in exactly opposite directions,
  and their amplitudes are in the ratio `m_B : m_A`. The mass *ratio* therefore falls
  straight out of the data, with no mass–luminosity relation and no assumption about `r`.
  One star alone can never give you this.
* **The frame is shared.** Both stars sit on one sky, moving with one systemic motion,
  so the separation and the relative proper motion are measured in a common frame at the
  precision of the abscissae — tens of microarcseconds — rather than as the difference of
  two independently-solved catalogue entries.
* **There is one parallax, not two.** Fitted separately, the two sources return two
  parallaxes that disagree at the noise level. Fitted together, they share `plx`, and
  what was a discrepancy becomes what it physically is: `z`, the line-of-sight separation
  of the two stars.

### The pair

[GJ 15](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=GJ+15+A) (Groombridge 34) is a
pair of M dwarfs 3.56 pc away, about 34″ apart on the sky. Both components are in Gaia DR4,
two and a half magnitudes apart in `G`. As before, we take the scan geometry and the noise of
each from its real table. This pair does show curvature, so we fit an acceleration along with
the five single-star parameters, and take the scatter that is left:

```@example 2
using Octofitter, Distributions
using CairoMakie, PairPlots
using Statistics, Random
include(joinpath(@__DIR__, "data", "tutorial-data.jl")) # hide

function template(gaia_id)
    real_transits = reduce_dr4_transits(tutorial_dr4(gaia_id))
    star = five_parameter_fit(real_transits; acceleration=true)
    σ_transit = std(star.residuals)
    n = length(real_transits)
    transits = Table(; real_transits.epoch, real_transits.scan_pos_angle,
        real_transits.parallax_factor_al,
        centroid_pos_al = zeros(n), centroid_pos_error_al = fill(σ_transit, n))
    # The star's position at J2017.5 in degrees, from its offset to the tangent point
    dec0 = first(real_transits.dec0)
    ra  = first(real_transits.ra0) + star.ra_offset / (3.6e6 * cosd(dec0))
    dec = dec0 + star.dec_offset / 3.6e6
    return (; transits, σ_transit, ra, dec, star.pmra, star.pmdec, star.plx)
end

star_A = template(385334230892516480)   # GJ 15 A
star_B = template(385334196532776576)   # GJ 15 B
transits_A, transits_B = star_A.transits, star_B.transits

(; n_A = length(transits_A), n_B = length(transits_B),
   star_A.σ_transit, σ_transit_B = star_B.σ_transit,
   plx_A = star_A.plx, plx_B = star_B.plx)
```

At 34″ the two stars share the scan law almost exactly, but they do *not* get the same
transits.

### The relative orbit, as a state vector

A 34″ separation at 3.56 pc is 122 AU, which for two M dwarfs is a period of order
1500 years. Over Gaia's 5.4-year baseline the pair moves through less than half a percent
of its orbit, and `a`, `e`, `i`, `ω`, `Ω`, `tp` are wildly degenerate with one another —
but the *state* is not. Position and velocity at one epoch are exactly what a short arc
measures, so parametrize with them: Octofitter accepts a
[Cartesian state](https://sefffal.github.io/PlanetOrbits.jl/dev/parametrizations/#Cartesian-initial-conditions)
(`x`, `y`, `z`, `vx`, `vy`, `vz` at an `epoch`) in place of the six elements.

The data already give four of those six directly — the sky separation and the
difference of the two proper motions — and the radial velocities give a fifth. Only the
line-of-sight separation `z` is unmeasured.

```@example 2
ref_epoch_mjd = 57936.375        # J2017.5, the DR4 reference epoch

plx0   = (star_A.plx + star_B.plx) / 2
Δpmra  = star_B.pmra  - star_A.pmra
Δpmdec = star_B.pmdec - star_A.pmdec
sep_ra_mas  = (star_B.ra - star_A.ra) * cosd(star_A.dec) * 3.6e6
sep_dec_mas = (star_B.dec - star_A.dec) * 3.6e6

x_cat,  y_cat  = sep_ra_mas / plx0, sep_dec_mas / plx0   # AU
vx_cat, vy_cat = Δpmra / plx0, Δpmdec / plx0             # AU / julian year
vz_cat = (10.735 - 11.222) / 4.740470446                 # Gaia DR4 radial velocities, B − A

(; separation_arcsec = hypot(sep_ra_mas, sep_dec_mas)/1000,
   x_cat, y_cat, vx_cat, vy_cat, vz_cat)
```

!!! note "Which way is which"
    The Cartesian axes are `x` towards +RA (east), `y` towards +Dec (north) and `z` *away*
    from the observer, in AU, with velocities in AU per julian year — the same triad
    PlanetOrbits' `posx` and `velx` report. One AU per julian year is 4.740470446 km/s,
    which is the only conversion above that is not a unit change.

### The bodies

```@example 2
A = Body(
    name="A",
    variables=@variables begin
        mass ~ Uniform(0.05, 0.9)         # M⊙
    end
)

B = Body(
    name="B",
    about=A,
    variables=@variables begin
        mass ~ Uniform(0.02, 0.6)         # M⊙
        # The position of B relative to A on the sky, and its rate of change…
        sep_ra  ~ Normal(sep_ra_mas,  300)   # mas
        sep_dec ~ Normal(sep_dec_mas, 300)
        Δpm_ra  ~ Normal(Δpmra,  5)          # mas/yr
        Δpm_dec ~ Normal(Δpmdec, 5)
        # …give the state vector, in AU and AU / julian year
        x  = sep_ra  / system.plx         # east
        y  = sep_dec / system.plx         # north
        vx = Δpm_ra  / system.plx
        vy = Δpm_dec / system.plx
        z  ~ Uniform(-250, 250)           # AU, away from us — nothing measures this
        vz ~ Normal(vz_cat, 0.02)
        epoch = $ref_epoch_mjd
    end
)
nothing # hide
```

The priors on the separation and its rate are centred on those values and are *far* wider than
their errors: they say "the two stars are where Gaia says, to within 0.3 arcseconds",
not "the single-star answer is the answer". `z` and the two masses are the quantities nothing
outside this fit constrains.

!!! tip "Sample what the data measure"
    Gaia measures the separation in mas, not in AU. Sampling `x` directly would tie it to the
    parallax: a small change in `plx` needs a matching change in `x`, and the sampler has to
    creep along that line. With the separation in mas as the sampled variable, and `x` derived from it,
    this fit took 18 times fewer steps.

### Two observations, one frame

Each source is one [`GaiaDR4AstromObs`](@ref) whose `target` is the body it *is*
(`target=A`, `target=B` — not `Photocentre`, because these two stars are resolved 34″
apart and never blend into one centroid), measured against the system barycentre.

Both read the *same* reference-point motion out of the system block. That sharing is the
whole point: give each observation its own `pmra`/`ra_offset_mas` and the relative
proper motion — which is the entire wide-orbit signal — drops out of the likelihood.

```@example 2
frame_variables() = @variables begin
    astrometric_jitter = 0.0
    ra_offset_mas  = system.bary_ra_offset_mas
    dec_offset_mas = system.bary_dec_offset_mas
    pmra  = system.bary_pmra
    pmdec = system.bary_pmdec
    ref_epoch = $ref_epoch_mjd
end

obs_A = GaiaDR4AstromObs(transits_A;
    target = A, ref = Barycentre, name = "DR4_A", variables = frame_variables())
obs_B = GaiaDR4AstromObs(transits_B;
    target = B, ref = Barycentre, name = "DR4_B", variables = frame_variables())

sys = System(
    name="GJ15",
    bodies=[A, B],
    observations=[obs_A, obs_B],
    variables=@variables begin
        plx ~ Uniform(200, 350)                # mas — one parallax for both sources
        ra_offset_A_mas  ~ Normal(0, 500)      # star A's own position…
        dec_offset_A_mas ~ Normal(0, 500)
        pmra_A  ~ Normal(star_A.pmra, 50)       # …and star A's own proper motion
        pmdec_A ~ Normal(star_A.pmdec, 50)
        # …from which the barycentre's follows. A *deferred* line — it names a body —
        # so it may build and solve `system_interim` to ask where A sits relative to
        # the barycentre in this draw.
        Δ_A = anchor_offsets(system_interim, :A, $ref_epoch_mjd)
        bary_ra_offset_mas  = ra_offset_A_mas  - Δ_A.ra_cosdec
        bary_dec_offset_mas = dec_offset_A_mas - Δ_A.dec
        bary_pmra  = pmra_A  - Δ_A.pmra
        bary_pmdec = pmdec_A - Δ_A.pmdec
    end
)
model = Octofitter.LogDensityModel(sys)
```

!!! note "Anchor the frame on a star, not on the barycentre"
    Sampling `bary_ra_offset_mas` directly looks simpler and samples far worse. The
    barycentre lies a fraction `m_B/(m_A+m_B)` of the way from A to B, so its sky position
    moves 34 arcseconds per unit of mass fraction — while the abscissae pin each star's
    position to well under a tenth of a milliarcsecond. Mass ratio and frame position
    therefore slide together along a ridge several thousand times longer than it is wide,
    and NUTS spends every iteration at its maximum tree depth crawling along it.

    Anchoring on star A removes the ridge outright: A's modelled position becomes
    `ra_offset_A_mas` whatever the mass ratio does, and the mass ratio is left to be
    determined by the curvature, which is what actually measures it.

    This is the same reconditioning that [`AnchoredFrame`](@ref) performs for models with an
    absolute frame. [Anchoring the frame to the star](@ref dr4-anchored) explains
    `system_interim` and [`anchor_offsets`](@ref).

!!! note "Fitting the real pair"
    This simulation keeps the simple frame, in which both stars share one tangent plane. For
    the real tables use the absolute frame instead: each source has its own tangent point, and
    a separation of 34″ must be projected exactly. See
    [Two sources, one frame](@ref dr4-two-sources).

### Simulate both sources

One call generates data for every observation in the system, so both tables come out of
the same trajectory and are automatically consistent with one another.

```@example 2
mass_A_true, mass_B_true, z_true = 0.38, 0.15, 60.0
f_B_true = mass_B_true / (mass_A_true + mass_B_true)

shared_frame = (;
    astrometric_jitter = 0.0,
    ra_offset_mas  = f_B_true * sep_ra_mas,
    dec_offset_mas = f_B_true * sep_dec_mas,
    pmra  = star_A.pmra  + f_B_true * Δpmra,
    pmdec = star_A.pmdec + f_B_true * Δpmdec,
    ref_epoch = ref_epoch_mjd,
)

params_to_simulate = (
    plx = plx0,
    ra_offset_A_mas = 0.0,
    dec_offset_A_mas = 0.0,
    pmra_A = star_A.pmra,
    pmdec_A = star_A.pmdec,
    bodies = (
        A = (; mass = mass_A_true),
        B = (; mass = mass_B_true, x = x_cat, y = y_cat, z = z_true,
               vx = vx_cat, vy = vy_cat, vz = vz_cat, epoch = ref_epoch_mjd),
    ),
    observations = (DR4_A = shared_frame, DR4_B = shared_frame),
)

Random.seed!(4)
sim_system = Octofitter.generate_from_params(model.system, params_to_simulate; add_noise=true)
sim_model = Octofitter.LogDensityModel(sim_system)
```

!!! warning "`generate_from_params` reads `observations` verbatim"
    It does **not** re-evaluate an observation's derived variables: whatever
    `params_to_simulate.observations` holds is what the simulated data are built from, and
    a missing entry silently means *zero* — here, a binary with no proper motion at all.
    That is why `shared_frame` above spells the frame out again instead of leaving it to
    the `bary_*` lines. If you would rather not repeat yourself, build the parameter
    tuple with `model.arr2nt(θ)` or [`drawfrompriors`](@ref) and edit it, which fills the
    derived entries for you.

The injected truth is a real orbit: masses from the two stars' spectral types, the state
vector from the stars' real motion, and a line-of-sight separation of 60 AU — which no
measurement constrains, so it is a free choice. Together they give `a ≈ 105 AU` and
`P ≈ 1500 yr`. The signal we are asking DR4 for is the *curvature* that this orbit imprints
over 5.4 years: about 0.3 mas for star A and 0.7 mas for star B, against per-transit
scatters of 0.05 and 0.06 mas.

### Fit

The starting point hands the sampler the catalogue's answer for the well-known
quantities — where the stars are, how fast they move, the parallax — and leaves the masses
and the depth to be found.

```@example 2
init_chain = initialize!(Random.Xoshiro(1), sim_model, (;
    plx = plx0,
    ra_offset_A_mas = 0.0,
    dec_offset_A_mas = 0.0,
    pmra_A = star_A.pmra,
    pmdec_A = star_A.pmdec,
    bodies = (B = (; sep_ra = sep_ra_mas, sep_dec = sep_dec_mas, Δpm_ra = Δpmra, Δpm_dec = Δpmdec),),
))
chain = octofit(Random.Xoshiro(1), sim_model; adaptation=1000, iterations=1000)
```

!!! note "Why plain NUTS is enough here"
    The single-source fit earlier on this page needs [`octofit_pigeons`](@ref) because a
    lone reflex wobble leaves genuinely separated solutions — the ±180° ambiguity in `Ω`,
    and period aliases against the scan window. A *resolved* pair has neither: we can see
    which star is which and where each one is, so there is one mode, and the difficulty is
    its shape rather than its multiplicity. Parallel tempering will sample this model too;
    what neither sampler rescues is the barycentric frame parametrization the note above
    warns about.

`octoplot` finds both observations and draws a panel per source, so the residual strips
are the first check that both tables are being fit and not just one:

```@example 2
octoplot(sim_model, chain)
```

### What came out

```@example 2
f_B_post = vec(chain[:B_mass]) ./ (vec(chain[:A_mass]) .+ vec(chain[:B_mass]))
M_tot    = vec(chain[:A_mass]) .+ vec(chain[:B_mass])
pct(v) = (; median = median(v), lo = quantile(v, 0.16), hi = quantile(v, 0.84))

(; mass_fraction = pct(f_B_post), truth_mass_fraction = f_B_true,
   total_mass = pct(M_tot),       truth_total_mass = mass_A_true + mass_B_true,
   parallax = pct(vec(chain[:plx])), truth_parallax = plx0,
   z = pct(vec(chain[:B_z])),     truth_z = z_true)
```

The mass fraction is a **measurement**. The prior on it — implied by the two independent
mass priors, which say nothing about the ratio — is a broad hump covering 0.19–0.63 at
68%; the posterior is about ten times narrower, and within 2σ of the truth. That came from
nothing but the ratio of the two stars' curvatures.

The total mass is not. What the accelerations actually constrain is `M / r³`, and `r`
depends on the depth `z` that nothing measures — so `M_tot` and `z` trace out a single
curve, whose ends are cut off by the mass priors rather than by the data.

```@example 2
mass_A_prior = rand(Uniform(0.05, 0.9), 200_000)
mass_B_prior = rand(Uniform(0.02, 0.6), 200_000)
f_B_prior    = mass_B_prior ./ (mass_A_prior .+ mass_B_prior)

fig = Figure(size=(760, 320))
ax1 = Axis(fig[1,1], xlabel="mass fraction  mᴮ / (mᴬ + mᴮ)", ylabel="density",
           limits=(0, 1, nothing, nothing))
hist!(ax1, f_B_prior, bins=60, normalization=:pdf, color=(:grey, 0.35), label="prior")
hist!(ax1, f_B_post, bins=40, normalization=:pdf, color=(:steelblue, 0.75),
      label="posterior")
vlines!(ax1, [f_B_true], color=:red, linewidth=2, label="truth")
axislegend(ax1, position=:rt, framevisible=false)

ρ = hypot(x_cat, y_cat)                     # projected separation [AU]
zs = range(-170, 170, length=200)
ax2 = Axis(fig[1,2], xlabel="line-of-sight separation z [AU]", ylabel="total mass [M⊙]",
           limits=(nothing, nothing, 0.2, 1.5))
scatter!(ax2, vec(chain[:B_z]), M_tot, markersize=3, color=(:black, 0.12))
lines!(ax2, zs, (mass_A_true + mass_B_true) .*
       ((ρ^2 .+ zs.^2) ./ (ρ^2 + z_true^2)).^1.5, color=:red, linestyle=:dash)
scatter!(ax2, [z_true], [mass_A_true + mass_B_true], color=:red, marker=:star5,
         markersize=18)
fig
```

The dashed curve is `M ∝ r³` at the measured acceleration, drawn through the injected
truth — the posterior lies along it, which is the degeneracy stated exactly. Breaking it
takes information from outside these two tables: a mass–luminosity relation, an
independent distance for each component, or simply a longer baseline.

```@example 2
octocorner(sim_model, chain, small=true)
```

### Extending it

* **An inner companion.** A planet around either star is one more `Body`. Nothing else in
  the model changes — its reflex enters the same abscissae, on the same trajectory:

  ```julia
  b = Body(name="b", about=A, variables=@variables begin
      mass ~ LogUniform(0.1mjup, 30mjup)
      a ~ LogUniform(0.5, 10);  e ~ Uniform(0, 0.9)
      ω ~ Uniform(0, 2pi);      i ~ Sine();  Ω ~ Uniform(0, 2pi)
      θ ~ Uniform(0, 2pi);      epoch = $ref_epoch_mjd
  end)
  # …then `bodies=[A, B, b]`; `obs_A` still says `target=A`.
  ```

* **Blended sources.** If a component is itself an unresolved pair, its source tracks the
  photocentre of *that pair only*: write `target = Photocentre(:G, (Ba, Bb))` and give
  those bodies a `flux_G`. The [`GaiaDR4AstromObs`](@ref) docstring works through the 2+2
  quadruple case.

* **An early position.** With an absolute frame, a [Hipparcos or Tycho-2 position](@ref hiptyc)
  of either star joins the same system, with `target` naming that star.
