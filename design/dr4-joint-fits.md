# Joint FGS + Gaia DR4 + Hipparcos-Legacy + RV fits

Status: API frozen 2026-12-01; implemented in `src/likelihoods/hipparcos-legacy.jl`, tests `test/v2/hipparcos-legacy.jl`, `test/v2/fgs.jl` (branch `feat/fgs-dr4`). Per-target model scripts
are written against the names in §1; changes there will be announced, not made
silently.

## 1. Final API (what a model block looks like)

```julia
using Octofitter, OctofitterRadialVelocity, Distributions

# --- data -------------------------------------------------------------------
fgs  = FGSEpochAstromObs(fgs_fits; host=:A)            # unchanged API
dr4  = GaiaDR4AstromObs(dr4_table; target=Photocentre)  # v9.1 API, unchanged
row  = (; hip=..., ra_gaiaframe=..., ...)               # one hipparcos.parquet row
                                                        # (NamedTuple / DataFrameRow / anything
                                                        #  with getproperty per column)
hipL = HipparcosLegacyObs(row;
          target=:A,                 # body the Hipparcos entry is centred on
          blends=(),                 # bodies whose light enters the Hp photocentre
          ref=Barycentre,            # must be Barycentre (absolute frame)
          kG=1.6238511966492775,     # model.json["scale_parameters"]["kG"] of the
                                     # SAME catalogue release the row came from
          pm_rows=false,             # false: 2-row datum (position at t_star)
                                     # true : 4-row datum (pos + PM at J1991.25)
          hip_id=row.hip,            # default; IAD loaded via hipparcos_iad()
          iad=nothing,               # or a preloaded (; table, hip_sol)
          name="HipLegacy")
rv   = RadialVelocityObs(rv_tab; target=:A, name="HIRES",          # v9 core API,
          variables=@variables begin                              # one per instrument
              offset ~ Normal(0, 100); jitter ~ LogUniform(0.1, 100)
          end)

# --- model ------------------------------------------------------------------
sys = System(
    name = "target",
    companions = [b],                 # planets as usual
    observations = [fgs, dr4, hipL, rv],
    variables = @variables begin
        M = ...
        # Absolute frame -- THE FRAME IS GAIA DR4's.
        Δra_mas  ~ Normal(0, 1000)
        Δdec_mas ~ Normal(0, 1000)
        ra   = $ra_cat  + Δra_mas  / (3.6e6 * cosd($dec_cat))
        dec  = $dec_cat + Δdec_mas / 3.6e6
        plx  ~ Uniform(...)
        pmra ~ Uniform(...)
        pmdec ~ Uniform(...)
        rv   ~ Normal(rv_cat_ms, σ_ms)   # m/s; drives perspective in FGS & HipLegacy
        ref_epoch = $(fgs.ref_epoch_mjd)  # see §3: must equal the FGS REFSOL epoch
    end)
```

No new observation variables. `HipparcosLegacyObs` declares none (only the
optional `fluxratio_hip` override shared with `HipparcosIADObs`). `FGSEpochAstromObs` keeps its
existing variables (`wedge_x`, `wedge_y`, `offsets_u`, `locks`, `drift`).

**Frame offsets: none.** Per William (2026-12-01), the FGS products and the
Legacy catalogue will both be recalibrated natively on DR4 before production
fits, so their frames are taken as identical to the system (DR4) frame. No
FGS→DR4 or DR3→DR4 offset variables exist. For interim fits against the
DR3-based products this is a known approximation (DR3−DR4 frame difference is
not yet measured).

## 2. Conventions

* Units: mas, mas/yr, deg for `ra`/`dec`, m/s for system `rv`, MJD for epochs.
* System frame: `ra, dec, pmra, pmdec, plx` are the **barycentre's** DR4-frame
  values at `ref_epoch`; PlanetOrbits propagates rigorously (perspective
  included, from `rv`).
* `barycentric_lighttime`: all three astrometric types are catalog-convention
  data (`reduced_lighttime_free = true` for `GaiaDR4AstromObs`,
  `HipparcosIADObs`, `HipparcosLegacyObs`), so the `:auto` resolver pins it
  off. Leave it on `:auto`. (FGS's mixed-convention reference track is
  documented in its docstring; it does not declare.)
* HipparcosLegacy residual sign: `r = datum − model`, datum − model in the
  local plane about the datum position, α* includes cos δ.

## 3. ref_epoch: one gotcha

`FGSEpochAstromObs` refuses a system whose `ref_epoch` differs from the
product's REFSOL epoch (DR3: J2016.0 = MJD 57388.5) by more than a day, because
its differential parallax `plx − REFSOL.plx` is defined at that epoch.
`GaiaDR4AstromObs` and `HipparcosLegacyObs` accept any `ref_epoch`. So in a
joint fit set `ref_epoch = J2016.0` (not DR4's own reference epoch); priors
built from DR4 catalogue values must then be propagated to J2016.0 (or kept
wide enough that it does not matter). The REFSOL epoch is read from the product (REFSOL `EPOCH_JYEAR`), never assumed
(tested: `test/v2/fgs.jl`). Once the products are re-anchored on DR4 rows
(REFSOL at J2017.5 = MJD 57936.375), set `ref_epoch = $(fgs.ref_epoch_mjd)`
as written in §1 and it equals DR4's own epoch.

## 4. HipparcosLegacyObs model (Recipe B, WRITEUP §11.4/§11.5)

Datum (`pm_rows=false`, 2 rows): the Hipparcos position in the Gaia frame at
`t⋆ = J1991.25 + t_star`:

    α*_d = ra_gaiaframe + (pmra_hip − frame_dpmra)·t_star   (in the tangent plane)
    δ_d  = dec_gaiaframe + (pmdec_hip − frame_dpmdec)·t_star
    Σ    = hip_c_{aa,ad,dd} + frame_var_{aa,ad,dd} + (kG² − 1)·gaia_c_{aa,ad,dd}

Datum (`pm_rows=true`, 4 rows, J1991.25): (ra_gaiaframe, dec_gaiaframe,
pmra_hip − frame_dpmra, pmdec_hip − frame_dpmdec),

    Σ = hip_cov_{ra,dec,pmra,pmdec} 4×4
        + blockdiag(frame_var, frame_pm_var)
        + blockdiag((kG² − 1)·gaia_c, 0)

(`gaia_c` is given at t_star; for |t_star| ≈ 0.1 yr the difference from
J1991.25 is negligible — documented approximation.)

Model: the barycentre propagated by PlanetOrbits to the datum epoch
(`frame_position`, gnomonic about the datum position), plus for PM rows the
frame's apparent proper motion at J1991.25, plus `H·δa`, where `δa_i` is the
along-scan Hipparcos response (BINARYS photocentre, `_hippacentre!`) of
`target`+`blends` relative to `ref` at each IAD transit and `H = (AᵀWA)⁻¹AᵀW`
is the 2007-reduction operator rebuilt from the IAD (W = 1/sres², rejected
scans dropped). Position rows at t⋆ use `H_pos + t_star·H_pm`.

The Hipparcos parallax row is not used (Recipe B position datum only).
