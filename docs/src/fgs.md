# [Hubble FGS Epoch Astrometry](@id fit-fgs)

From the 1990s to the 2010s, the Fine Guidance Sensors (FGS) of the Hubble Space Telescope
measured the positions of more than a hundred stars. Those epochs are still valuable: they
extend Gaia's time baseline by up to two decades.

The [pickle-fgs](https://github.com/sefffal/pickle-fgs) project has reduced the raw FGS1r
observations again, with Gaia DR4 as the reference. It publishes one small file per star. Each
file holds one position per HST orbit, in the frame of Gaia DR4, with a full covariance matrix.
This tutorial shows how to fit such a file with [`FGSEpochAstromObs`](@ref).

Our target is HD 33636, a Sun-like star at 30 pc. Its radial velocities show a companion on a
5.8 year orbit with a minimum mass of about 9 Mjup. [Bean et al. (2007)](https://arxiv.org/abs/0705.1861)
added FGS astrometry and found an almost face-on orbit, ``i = 4.0 ± 0.1°``. That makes the
companion a small star of 142 ± 11 Mjup and not a planet. Later work with Hipparcos and Gaia
found much lower masses. Radial velocities give every orbital element except the inclination
and the node, so there is one question for the astrometry: how large is the star's orbit on the
sky?

We will use the following packages:

```@example 1
using Octofitter
using OctofitterRadialVelocity
using PlanetOrbits
using Distributions
using Pigeons
using CairoMakie
using PairPlots
using Statistics
```

## Load the file

The files are attached to the [releases of pickle-fgs](https://github.com/sefffal/pickle-fgs/releases),
together with an index of all 114 stars (`index.csv`). We download the one for HD 33636:

```@example 1
fgs_file = download(
    "https://github.com/sefffal/pickle-fgs/releases/download/v1.0/hd33636_fgs1r.fits",
    "hd33636_fgs1r.fits"
)
```

We begin with the star on its own, without a companion. A lone body is the barycentre of
its system, so it moves with constant velocity plus parallax:

```@example 1
star = Body(
    name="A",
    variables=@variables begin
        mass = 1.0 # not important for this first example
    end
)

fgs_star = FGSEpochAstromObs(fgs_file; host=star)
```

The offsets in the file are measured from a reference solution, normally the star's row in
Gaia DR4. It is only the origin of the coordinates, not a prior:

```@example 1
ref = fgs_star.refsol
```

Here are the epochs. `dx` and `dy` are the offsets in right ascension and declination from
the path of the reference solution [mas]:

```@example 1
tab = fgs_star.table
years = mjd2date.(tab.epoch_utc)
(; n_orbits = length(tab.epoch), first = first(years), last = last(years),
   typical_σ = (median(tab.σ_x), median(tab.σ_y)))
```

```@example 1
jyear = tab.tau .+ ref.epoch_jyear
fig = Figure(size=(700, 450))
for (row, (y, σ, label)) in enumerate(((tab.dx, tab.σ_x, "Δα* [mas]"), (tab.dy, tab.σ_y, "Δδ [mas]")))
    panel = Axis(fig[row, 1]; ylabel=label, xlabel="year", xticks=2005:2010)
    errorbars!(panel, jyear, y, σ)
    scatter!(panel, jyear, y)
end
fig
```

There are three seasons: 2005.6--2006.0, 2006.6--2006.8 and 2008.9. Bean et al. had only the
first two.

!!! warning "Epochs share much of their error"
    The error bars above show only the diagonal of the covariance matrix. All epochs are tied
    to the same few reference stars, and the orbits of one season share an extra error, so ten
    orbits are not ``\sqrt{10}`` times better than one. `FGSEpochAstromObs` always uses the full
    matrix. For the same reason it cannot be split into subsets of epochs for cross validation.

## Parallax and proper motion

Each file contains the parallax that its own pipeline finds from a fit without a companion.
[`FGSEpochAstromObs`](@ref) repeats that fit when it loads the file, and warns if the two differ.
You can call the same function yourself:

```@example 1
gls = fgs_gls_fit(fgs_star)
(; octofitter = (gls.parallax_mas, gls.sigma[3]),
   file = (fgs_star.meta.plx_check_mas, fgs_star.meta.plx_check_sigma))
```

Now the same fit as a model that we can sample from. FGS positions are absolute, so the
system needs a full absolute frame, defined at the epoch of the reference solution (J2017.5
for Gaia DR4). We sample the position as an offset in mas:

```@example 1
t_mean = mean(tab.tau) # mean epoch of the data, in years from ref_epoch

frame = @variables begin
    plx   ~ Uniform(1, 100)
    pmra  ~ Normal(ref.pmra, 20)
    pmdec ~ Normal(ref.pmdec, 20)
    # Position offsets from the reference solution at the *mean epoch of the data* [mas]
    dra   ~ Normal(0, 200)
    ddec  ~ Normal(0, 200)
    ra  = $(ref.ra)  + (dra  - $t_mean * (pmra  - $(ref.pmra)))  / 3.6e6 / cosd($(ref.dec))
    dec = $(ref.dec) + (ddec - $t_mean * (pmdec - $(ref.pmdec))) / 3.6e6
    rv  = $(ref.rv_kms * 1e3) # m/s
    ref_epoch = $(fgs_star.ref_epoch_mjd)
end

sys_star = System(
    name="HD33636_star",
    bodies=[star],
    observations=[fgs_star],
    variables=frame
)
model_star = Octofitter.LogDensityModel(sys_star)
```

!!! tip "Why the mean epoch?"
    The data were taken about 11 years before `ref_epoch`. A small change of the proper motion
    therefore moves the position at `ref_epoch` a lot, and the two would be almost perfectly
    correlated. Defining `dra` and `ddec` in the middle of the data removes that correlation
    and makes the model much easier to sample.

```@example 1
initialize!(model_star)
chain_star = octofit(model_star)
```

```@example 1
compare(name, x, μ, σ) = println(rpad(name, 8),
    " sampled: ", round(mean(x), digits=2), " ± ", round(std(x), digits=2),
    "   linear fit: ", round(μ, digits=2), " ± ", round(σ, digits=2))
compare("plx",   chain_star["plx"],   gls.parallax_mas, gls.sigma[3])
compare("pmra",  chain_star["pmra"],  gls.pmra_mas_yr,  gls.sigma[4])
compare("pmdec", chain_star["pmdec"], gls.pmdec_mas_yr, gls.sigma[5])
```

### Nuisance parameters

The chain also contains `FGS_wedge_x` and `FGS_wedge_y`. HD 33636 is too bright for the usual
filter, so it was observed through a neutral-density filter (F5ND), which shifts the image by a
few mas. The shift is fixed to the detector while the telescope rolls with the seasons, so it
looks much like parallax. The file gives a measured value with an error, and that is the default
prior:

```@example 1
fgs_star.wedge_prior_mean, fgs_star.wedge_prior_sigma
```

Do not fix these to a constant, or the error of the parallax will be too small. Some products
of the format carry two more blocks, `locks` and `drift`, that are handled in the same way; no
file of release v1.0 has them. The errors of the reference stars are already in the covariance
matrix. To see them as parameters, use `marginalize=false`: the results for the star do not
change.

## Add the companion

The radial velocities are from Keck/HIRES ([Butler et al. 2017](https://ui.adsabs.harvard.edu/abs/2017AJ....153..208B)).
They cover 1998 to 2019, more than three and a half orbits. The detector of HIRES was replaced
in August 2004, so we allow each part its own zero point and jitter:

```@example 1
hires = OctofitterRadialVelocity.HIRES_rvs("HD33636")
upgrade = 53237 # MJD of the detector upgrade

A = Body(
    name="A",
    variables=@variables begin
        mass ~ truncated(Normal(1.02, 0.03), lower=0.5) # Msol, the value used by Bean et al.
    end
)

b = Body(
    name="b",
    about=A,
    variables=@variables begin
        # The velocities measure the minimum mass, so sample that directly.
        msini ~ LogUniform(1mjup, 100mjup)
        i ~ Sine()               # random orientations
        mass = msini / sin(i)
        P ~ Uniform(1900, 2300)  # days
        e ~ Uniform(0, 0.99)
        ω ~ Uniform(0, 2pi)
        Ω ~ Uniform(0, 2pi)
        M0 ~ Uniform(0, 2pi)     # mean anomaly at `epoch`
        epoch = 53600.0
    end
)

rv_pre = MarginalizedRVObs(
    hires[hires.epoch .< upgrade];
    target=A, ref=Barycentre,
    name="HIRES_pre",
    variables=@variables begin
        jitter ~ LogUniform(0.1, 100) # m/s
    end
)
rv_post = MarginalizedRVObs(
    hires[hires.epoch .>= upgrade];
    target=A, ref=Barycentre,
    name="HIRES_post",
    variables=@variables begin
        jitter ~ LogUniform(0.1, 100) # m/s
    end
)

# `companions` lists the bodies whose light could blend into the star.
# Without a `flux_FGS` variable they are dark, which is right here.
fgs = FGSEpochAstromObs(fgs_file; host=A, companions=(b,))

sys = System(
    name="HD33636",
    bodies=[A, b],
    observations=[fgs, rv_pre, rv_post],
    variables=frame
)
model = Octofitter.LogDensityModel(sys)
```

The inclination and node are only weakly constrained and can have more than one peak, so we use
parallel tempering:

```@example 1
initialize!(model)
chain, pt = octofit_pigeons(model, n_rounds=9, explorer=SliceSampler())
chain
```

[`octoplot`](@ref) shows the orbit and the velocities. It has no panel for FGS data yet, so we
will plot those ourselves below.

```@example 1
octoplot(model, chain)
```

```@example 1
octocorner(model, chain, small=true)
```

### What the astrometry adds

The velocities say nothing about the inclination, so with velocities alone its posterior is the
prior. We can draw from that prior to see what the FGS data changed:

```@example 1
msini = vec(chain["b_msini"]) ./ mjup
i_joint = vec(chain["b_i"])
mass_joint = msini ./ sin.(i_joint)
i_rv = rand(Sine(), 100_000)
mass_rv = rand(msini, 100_000) ./ sin.(i_rv)
# distance from an edge-on orbit does not depend on the direction of motion
faceon(i) = min(rad2deg(i), 180 - rad2deg(i))

fig = Figure(size=(760, 380))
ax1 = Axis(fig[1, 1]; xlabel="angle from face-on [°]", ylabel="fraction", limits=(0, 90, 0, nothing))
ax2 = Axis(fig[1, 2]; xlabel="companion mass [Mjup]", xscale=log10, xticks=[10, 20, 50, 100, 200])
for (i, m, label) in ((i_rv, mass_rv, "velocities only"), (i_joint, mass_joint, "velocities + FGS"))
    stephist!(ax1, faceon.(i); bins=0:3:90, normalization=:probability, label)
    stephist!(ax2, m; bins=10 .^ (0.9:0.05:2.4), normalization=:probability, label)
end
vlines!(ax1, 4.0; color=:black, linestyle=:dash, label="Bean et al. 2007")
vlines!(ax2, 142; color=:black, linestyle=:dash)
Legend(fig[2, 1:2], ax1; orientation=:horizontal)
fig
```

```@example 1
Mtot = vec(chain["A_mass"]) .+ vec(chain["b_mass"])
sma = cbrt.(Mtot .* (vec(chain["b_P"]) ./ 365.25) .^ 2)                          # AU
a_star = sma .* vec(chain["b_mass"]) ./ Mtot .* vec(chain["plx"])                # mas
# 16, 50, 84 and 95 %
pct(x) = round.(quantile(x, (0.16, 0.5, 0.84, 0.95)), sigdigits=4)
(; mass_Mjup = pct(mass_joint), mass_velocities_only = pct(mass_rv), star_orbit_mas = pct(a_star), P_days = pct(vec(chain["b_P"])),
   e = pct(vec(chain["b_e"])))
```

The FGS data cut off the nearly face-on orbits, and with them the tail towards high masses. But the
rest of the mass posterior comes from the velocities and the prior on the inclination: random
orientations are rarely close to face-on.
To see what the FGS data say by themselves, we should compare how well they fit, without a
prior.

### Fit quality against mass

We take the orbital elements that the velocities determine from the chain. For each
companion mass we then calculate the star's orbit for a range of nodes, subtract it from the
data, repeat the fit of parallax and proper motion, and keep the best ``χ²``:

```@example 1
med(name) = median(vec(chain[name]))
circmean(name) = mod2pi(atan(mean(sin.(chain[name])), mean(cos.(chain[name]))))
P, e, ω, M0 = med("b_P"), med("b_e"), circmean("b_ω"), circmean("b_M0")
tp = 53600.0 - M0 / 2pi * P

# Position of the star relative to the barycentre at the FGS epochs [mas]
function star_orbit(i, Ω)
    star = PlanetOrbits.Body(mass=1.02, name=:A)
    comp = PlanetOrbits.Body(mass=med("b_msini") / sin(i), name=:b)
    orbit = PlanetOrbits.Orbit(comp, about=star; P, e, ω, i, Ω, tp)
    s = PlanetOrbits.System((star, comp), (orbit,); plx=ref.parallax)
    traj = orbitsolve(s, fgs.table.epoch)
    x = [raoff(traj[k], :A, barycentre(s)) for k in eachindex(fgs.table.epoch)]
    y = [decoff(traj[k], :A, barycentre(s)) for k in eachindex(fgs.table.epoch)]
    return x, y
end

# χ² of the straight-line fit after subtracting an orbit
dof = 2length(tab.epoch) - 5
function chi2(x, y)
    test = deepcopy(fgs_star)
    test.table.dx .-= x
    test.table.dy .-= y
    return fgs_gls_fit(test).chi2red * dof
end
best_chi2(i) = minimum(chi2(star_orbit(i, Ω)...) for Ω in range(0, 2pi, length=37)[1:36])

chi2_no_orbit = chi2(0.0, 0.0)
incs = asin.(exp.(range(log(sind(3)), 0.0, length=30)))
masses = med("b_msini") ./ sin.(incs) ./ mjup
Δprograde   = best_chi2.(incs) .- chi2_no_orbit
Δretrograde = best_chi2.(pi .- incs) .- chi2_no_orbit

fig = Figure(size=(700, 420))
ax = Axis(fig[1, 1]; xlabel="companion mass [Mjup]", ylabel="χ² − χ²(no orbit)",
    xscale=log10, xticks=[10, 20, 50, 100, 200])
hlines!(ax, 0; color=:grey)
lines!(ax, masses, Δprograde; label="i < 90°")
lines!(ax, masses, Δretrograde; label="i > 90°")
vlines!(ax, 142; color=:black, linestyle=:dash, label="Bean et al. 2007")
axislegend(ax; position=:lt)
fig
```

Below about 30 Mjup the curve is flat: an orbit that small improves the fit by no more than
about 1, so the FGS data do not detect it. At 142 Mjup, the best orbit is worse than no orbit at
all by nearly 50, for either direction of motion. At 78 Mjup the difference is about 10. So these
data give an upper limit to the mass, and they do not support a stellar companion.

How robust is this?

- It needs all three seasons. Over the 1.2 years of 2005--2006, a small part of the orbit looks
  like a proper motion. With only the epochs that Bean et al. had, a fit to this file prefers
  neither case (the difference is −3). The season of 2008 separates the two.
- It does not rest on a single orbit, but one matters most: without the orbit of December 2005
  the difference falls from 48 to 21.
- If every season had an additional independent error of 1 mas, the difference would be 27; with
  2 mas it would be 11. The file already includes a season error of 0.5 mas.

### Look at the residuals

`PosteriorSeries` rebuilds the model for some draws of a chain, and `Octofitter.simulate`
returns the predicted offsets and the residuals. Here are the residuals, averaged over 100 draws:

```@example 1
series = PosteriorSeries(model, chain; N=100)
sims = [Octofitter.simulate(fgs, obscontext(series, fgs; draw=k)) for k in 1:length(series)]

fig = Figure(size=(700, 480))
for (row, (field, σ, label)) in enumerate(((:resid_x, tab.σ_x, "Δα* residual [mas]"),
                                           (:resid_y, tab.σ_y, "Δδ residual [mas]")))
    panel = Axis(fig[row, 1]; ylabel=label, xlabel="year", xticks=2005:2010)
    hlines!(panel, 0; color=:grey)
    resid = mean(getproperty(s, field) for s in sims)
    errorbars!(panel, jyear, resid, σ)
    scatter!(panel, jyear, resid)
end
fig
```

Epochs of one season move together, which is the shared error that the covariance matrix
describes. Do not judge the fit from the error bars alone. The straight-line fit has ``χ² = 55``
for 43 degrees of freedom, which is acceptable.

## Compare with the published orbits

| | star's orbit [mas] | inclination | companion mass |
|---|---|---|---|
| [Bean et al. (2007)](https://arxiv.org/abs/0705.1861), FGS + velocities | 14.2 ± 0.2 | 4.0 ± 0.1° | 142 ± 11 Mjup |
| Xiao et al. (2023), Hipparcos--Gaia + velocities | | | ~78 Mjup |
| [Kiefer et al. (2025)](https://arxiv.org/abs/2409.16993), Gaia DR3 | | | ~15 Mjup |
| [Gaia DR4 exoplanet catalogue](https://arxiv.org/abs/2612.15775), astrometry only | 0.87 ± 0.05 | 77 ± 2° | 6.3 ± 2.0 Mjup |
| This page, FGS + velocities | see above | not measured | upper limit |

The value of Xiao et al. is as quoted in the DR4 catalogue. That catalogue lists two solutions
for this star: the size and inclination above are from its orbital solution, and the mass is from
the other one, which also allows for an acceleration.

You can explore another orbit fit to this star's Gaia DR4 data on
[exopo.st](https://exopo.st/#/star/DR4-3238810137558836352?source=DR4GT5). It also finds a companion
of planetary mass, on an orbit seen far from face-on.

Our result disagrees with Bean et al., although most of the observations are the same. The new
reduction agrees with Gaia DR4: an orbit of about 1 mas, seen far from face-on, is fully
consistent with the FGS positions. So is the proper motion. The straight-line fit gives
181.8 ± 0.6 and −137.3 ± 0.5 mas/yr, where Gaia DR4 has 181.3 and −137.8. Bean et al. found
169.0 and −142.3 mas/yr, because their large orbit took up part of the proper motion.

!!! note "The notes in the file"
    The header of this file, and its entry in `index.csv`, describe the companion as an M dwarf
    that moves the star by more than 10 mas. That description comes from the literature, not from
    the positions in the file, and the fit above does not support it. Always read the notes on
    your star, but test them too.

## When are FGS data useful?

For HD 33636 the FGS data exclude a large orbit, but they are not precise enough to measure a
small one. With errors of about 2 mas per orbit, much of it shared, that is the usual situation
for planets. The data say more when

- **the orbit is large.** For nearby binaries the signal is enormous. A straight line fitted to
  the M-dwarf binary GJ 1081 has ``χ² ≈ 3800`` for 11 degrees of freedom.
- **the period is long.** Most FGS epochs are 7 to 17 years older than the middle of Gaia DR4, so
  together they can show a slow curve that neither would see alone.
- **the star is bright**, where Gaia is limited by systematic errors.

## Combine with Gaia

FGS positions are in the frame of Gaia DR4 and do not use Gaia's measurements of the target
itself. The two datasets are therefore independent, and no offset between their frames is needed.
For a star with a companion, use the epoch astrometry: add a [`GaiaDR4AstromObs`](@ref) next to the
FGS data, with the same `host` and the same system frame at J2017.5.

Do not use the star's catalogue parallax and proper motion as priors in such a fit. They come from
a model without a companion, and part of the orbit may be hidden in them.
