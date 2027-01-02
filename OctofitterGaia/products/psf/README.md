# PSF library of the DR4 epoch images, and the shape likelihood

Scripts that fit a PSF library to the Gaia DR4 epoch images of single stars, and a likelihood built on it. Research code: nothing in `OctofitterGaia` loads it yet, and
the package's image basis (`../build_image_basis_dr4.jl`) still comes from the first library (v1), whose light is wrong for companions in a few devices (below).

1. `EPSF.jl`, `build_library.jl`: tables and shape modes per device (libraries v1 and v2).
2. `v3/`: a library that is right out to 1.1″ along scan (v1 and v2 ended at 0.6″) and free of two table errors that matter for companions; and a likelihood for the *shape* of
   a star's images, compressed to small tables once per star, that carries no along-scan position. An astrometric likelihood of DPAC's centroids keeps that job, so the two can be
   used side by side without using anything twice.

Calibration: 26,040 stars of 33 golden-sample regions. The windows and library files are not in the repository. `PSF_WINDIR` and `PSF_LIBDIR` say where they are (default `win/` and
`lib/` here). `extract/extract_windows.py` cuts the windows of chosen stars from the release's files; the extraction of spurious windows around bright stars is not included
(`load_wide` in `v3/wide.jl` shows the layout it must have).

## The library

`Lib3()` in `shapefit.jl` assembles it from files in `$PSF_LIBDIR/v3` and `$PSF_LIBDIR/v2`. Nodes 15 × 45 mas, ±1.98 × ±2.70″.

| Part | File | What it is |
|---|---|---|
| core | `lib/v2/fov*_row*.h5` | one table per (field, row, strip, gate), \|along\| < 420, \|across\| < 950 mas, with a linear colour term |
| wide | `lib/v3/wide_*.h5` (`build_wide.jl`) | one-pixel table per (field, row, strip), pooled over gates, from isolated bright stars' own windows **and the spurious windows their spikes trigger** (`extract_wide.py`); blended in over 420–510 × 950–1130 mas |
| shape modes | `lib/v3/modes_*.h5` (`build_modes.jl`) | 16 per (field, row, strip), coefficients shared by a transit's strips, with an *expected* coefficient from time, CCD column, colour and G |
| 1-D windows | `lib/v3/oned_*.h5` (`build_1d.jl`) | G > 13: the 2-D image summed over twelve pixels plus a profile correction per strip |

Two physical constraints are applied when the parts are assembled. Each removes an error that v1 and v2 have.

**Light conservation** (`phase_sum`, `level!`, `conserve`). The tables were fitted with a free flux per window. That leaves them free to carry a factor that
depends on the star's sub-pixel position, because all samples of a window share it. A single star never shows it. A companion does: it sits at another sub-pixel
position than its star, so its light comes out wrong by that factor. Most devices are fine (0.4–0.8 % rms), a few ungated ones are not:

| worst of the 14 rows, rms | AF2 | AF6 | AF8 | AF5 | AF9 | AF3 |
|---|---|---|---|---|---|---|
| v1 (the library in the package's product) | 24 % | 18 % | 10 % | 8 % | 6 % | 5 % |
| v2 | 8 % | 4 % | 4 % | 2 % | 2 % | 2 % |

The factor averages out along either axis alone, so a plot against along-scan or across-scan phase does not reveal it.

**Band limit** (`bandlimit`). A 1.45 × 0.50 m aperture passes no detail finer than λ/D, and the pixels remove more. Nodes of 15 × 45 mas can carry finer detail,
which in a fitted table is noise. A noisy template is always fitted better by a slightly blurred copy of itself, and an equal pair a few mas apart *is* a blurred
copy. So table noise makes false close binaries out of every star. Measured as extra image variance along scan: 50–60 mas² for G > 13 and 22–33 mas² for
brighter stars, for real stars and equally for synthetic ones drawn from smooth tables and fitted with the rough ones (60 and 30). Held-out evidence picks a limit of
75 × 220 mas and falls steeply at 90 or 270. With it the offset is within 4 mas² of zero, and the 1-D windows fit at χ²/n 1.36 without any shape freedom (1.87 before).

## The shape likelihood

`Pix` holds a transit's samples, `whitening` its covariance at a reference scene, `Comp3` the compressed transit, `shape_ll` the star's ln L.

- Scene: star + companion at a sky offset and flux ratio; the library's image for both (a companion has its star's colour for now).
- Covariance: photon and read noise; 1.3 % of the local light; 1.3e-5 of the star's light per sample; per window its background, flux (0.8 %), shifts and a little shape;
  per transit its flux, across-scan shift (in effect free), the 16 shape modes about their expected values, and smooth patches (40 × 120 mas, 2 %) for what the modes miss. Widths by
  marginal likelihood of held-out stars (`calib_noise.jl`), checked against the scatter of fitted companion light.
- The star's along-scan place is free in every transit. That is what keeps position information out.
- The covariance is frozen at a reference scene, which makes ln L quadratic in the fluxes and lets M = T'S⁻¹r, V = T'S⁻¹T, R be tabulated over the companion's offset
  (7.5 × 45 mas grid, 6-point interpolation). For a faint companion the single star is a good reference. For a bright one the reference has to move to the solution
  (`fit_companion`, 1–5 rounds).
- Cosmic rays: a sample is left out if no other strip of the transit has light near that place (`one_strip_light`). A companion is in every strip, so the choice does
  not depend on the scene. It removes 0.1–0.5 % of samples and takes the worst 0.1 % of windows from χ²/n 59,000 to 8.

Cost: about 0.5 s per transit to compress (one thread; much less for 1-D windows), then 0.1–0.2 ms per star per evaluation.

## Results

Run of 2027-01-02. The pairs and the 18 singles were fitted with the code as it stands; widths, depth and injections with the star's across-scan place held to 3 mas (now free, last
paragraph but one), which moves no pair by more than 0.4 mas. Widths and depth also ran before one more change: the cosmic-ray mask now compares 1-D windows over
600 mas across scan instead of 200 (a saturated pair of samples had passed on one fast-drifting transit). On 35 other stars the change touches no sample.

**Width of single stars** (`v3/width.jl`; extra variance along scan over the library; an equal pair s apart adds s²/4). 149 held-out stars: median −4 to +2 mas² in every
magnitude class; star-to-star scatter 3–5 mas² for G < 12.9 and 11–14 for G 12.9–14.5, against stated errors of 1 and 2.3.

**That scatter follows colour**, so it is an error of the library, not of the stars (`v3/width_colour.py`): rank correlation with ν_eff +0.85 (G < 12.9) and +0.70
(G > 12.9); slope +4.6 and +10 mas² per 0.1 in ν_eff; taking a line out leaves 3.3 and 4.8 mas². The reddest stars go the other way: 146449455558175616 (BP−RP 4.8,
ν_eff 1.15) is fitted as a 23 mas pair, about +56 mas². The colour term is linear in ν_eff. Not fixed yet.

**False companions.** On 18 held-out singles of G 10.8–12.4 the best companion gains −80 to 420 in ln L (median 68). Eight of the 18 sit at 10–13 mas with flux ratios of
0.07–0.25: that is the width error above, not a companion. **Nothing closer than about 20 mas should be read from the shape yet.** On the injection run's 20 untouched
stars the median is 12 (it was 450 before the two table constraints).

**Depth** (`v3/nulls.jl`, 39 single stars): five times the scatter of fitted companion light, as ΔG, and the scatter of f/σ.

| G | 75–150 mas | 150–250 | 250–400 | 400–600 | f/σ, whole star | f/σ, one transit |
|---|---|---|---|---|---|---|
| 5–8 | 6.4 | 7.6 | 9.1 | 9.8 | 4.2 … 2.1 | 1.3–1.8 |
| 8–10 | 6.6 | 7.8 | 9.3 | 10.3 | 3.4 … 1.5 | 1.3–1.6 |
| 10–12 | 7.0 | 7.8 | 9.3 | 10.5 | 2.9 … 1.5 | 1.2–1.6 |
| 12–13 | 6.5 | 7.5 | 8.6 | 9.9 | 3.1 … 1.7 | 1.2–2.1 |
| 13–14.5 | 6.5 | 7.9 | 8.7 | 8.6 | 0.9 … 1.8 | 0.8–0.9 |

Single transits are nearly calibrated. A star's transits share part of their error, so its combined errors are 1.5 to 4 times too small for G < 13. This needs a term
shared by a star's transits before the likelihood can go into a posterior.

**Injections** (`v3/inject.jl`, 20 stars of G 7–14, blind search over 600 mas; found = within 25 mas or 15 % of the separation):

| | 110 mas | 200 mas | 320 mas | 500 mas |
|---|---|---|---|---|
| all found, or all but one | ΔG 3, 5, 6 | ΔG 5, 6.5 | ΔG 5, 7.5 | ΔG 6 |
| some | ΔG 7: 12/20 | ΔG 8: 7/17 | | |
| none, or one | | | ΔG 9: 0/14 | ΔG 8.5: 1/16; ΔG 10: 0/11 |

Magnitudes come back to 0.05 mostly. (found − true)/σ scatters by 1–4, as the nulls say.

**Catalogued pairs** (`v3/stars.jl`, 27 pairs of 0.16–0.45″, nothing from DR4 used as a start). 26 of 27 found with a fixed offset: median distance to DR4's secondary
1.9 mas, to the v1 fit 1.5 mas. Flux ratios sit 4 % above v1's in the median. Against DR4, 9 of 26 agree to 3 % and 14 to 20 %; for 9 DR4's secondary is brighter than ours,
by up to 3 mag, which the PSF-free check of the pairs wider than 260 mas confirms (`v3/raw_contrast.py`).

**Orbital motion shows** (`v3/slices.jl`). The 27th pair, 47319858020380800 (ϖ 24 mas), fails with a fixed offset because its companion moves 208 mas between
2015.4 and 2019.2. In four time slices each fit is good with errors of 0.2 mas. Relative motion from the pixels against the difference of DR4's two proper motions,
which the fit never saw [mas/yr], and the offset at 2017.5 [mas]:

| star | motion, pixels | motion, DR4 | offset, pixels | offset, DR4 |
|---|---|---|---|---|
| 47319858020380800 | 41.5, 34.9 | 38.7, 32.8 | −412.8, 86.8 | −408.9, 86.5 |
| 51571291528473344 | 2.5, −12.7 | 2.1, −12.3 | −282.0, 161.6 | −283.7, 159.8 |
| 658330254966115584 | 6.8, 0.2 | 6.7, 0.3 | 193.0, 100.2 | 185.9, 110.4 |
| 665988628332611328 | −0.8, 0.6 | −0.9, 0.7 | −107.5, −137.8 | −88.2, −159.7 |

The last two stay 12 and 29 mas from DR4's position at the same epoch. Both libraries agree with each other there to 4 mas and the fits are good; which side is wrong is not
settled. In a real model the reference scene has to follow the orbit.

**A wrong catalogue position** (`v3/displaced.jl`, `v3/displaced_single.jl`: the catalogue star moved by hand, everything fitted again). A neighbour's pull on DPAC's centroid, or an
unmodelled orbit, moves the catalogue track the windows are registered on. Six stars with a companion: moves of 10 and 28 mas change its offset by 0.5 mas at most and its light by
0.5 %. Two single stars: a false companion appeared (gain 400–1,700 at 10 mas, up to 15,000 at 28 mas), for two reasons, both mended on 2027-01-02. The single star's reference image now
moves to its own best place, as the pair's does (`single_star`), and the star's across-scan place is in effect free (`tshift` 60 mas, was 3). At 10 mas the gains are then those of the
unmoved star (77 and 41 against 73 and 42). At 28 mas they are still 918 and 557, because the reference moves along scan only. A model that knows the star's track should supply it.

**Next:** the colour term; a term shared by a star's transits; the companion's own colour (bright pairs fit at χ²/n 1.2–4.7, singles at 0.8–1.1); a reference scene that follows
an orbit; spurious windows out to several arcseconds.

## Order of the scripts

`extract/extract_windows.py`, `build_library.jl` (v1, v2), then in `v3/`: `build_wide.jl`, `build_modes.jl` (80 min on 14 cores), `build_1d.jl`. The usage is in each script's first lines.
Held-out stars have `(source_id >> 35) % 8 == 0`; neither the modes nor the 1-D tables have seen them (the v2 core tables have).
