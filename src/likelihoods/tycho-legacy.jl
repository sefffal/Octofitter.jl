# ---------------------------------------------------
# Tycho-2 positions from the HipTyc catalogue
#
# The companion of `HipparcosLegacyObs` for the catalogue's `tycho2.parquet`:
# the early-epoch measurement for stars whose Hipparcos solution is not a
# plain single-star five-parameter one (`early_epoch_use == "tycho2"` in
# `hipparcos.parquet`), and for the 2.3 million Tycho-only stars.
#
# The recipe is in the catalogue's write-up ("Using the catalogue"; "Close pairs
# and bright neighbours" for the blending response), used the Recipe B way: Gaia is modelled at the epoch level
# elsewhere, so the Tycho-2 observed position alone is the datum. The datum is
# forward-modelled with the Tycho-2 *scan design* (the catalogue's
# `tycho2_scan_design/v1`, SPEC.md): a Tycho-2 position is a full-mission,
# position-only least-squares average of the star-mapper transits, so it is a
# fixed linear functional of the star's path, Σ_k W_k path(t_k) + const.
# ---------------------------------------------------

# Across-scan information of one star-mapper transit relative to along scan
# (SPEC: r = 0.20, the value the design files were built with).
const _TYCSCAN_R = 0.2
# Uncertainty of the design's parallax-leak vector b per unit parallax²
# (SPEC "How wrong can W be", scan-law level): (aa, ad, dd).
const _TYCSCAN_QB = (2.5e-3, 6e-5, 8.3e-4)

"""
    _tycscan_parallax(ra, dec, X, Y, Z) -> (pα*, pδ)

Displacement per unit parallax at a barycentric Earth position `(X, Y, Z)`
[au] of a star at `(ra, dec)` [deg]: position(t) = barycentric position +
ϖ · (pα*, pδ). The convention of the design files (`tycho_scan.parallax_vectors`).
"""
@inline function _tycscan_parallax(ra, dec, X, Y, Z)
    sα, cα = sincosd(ra)
    sδ, cδ = sincosd(dec)
    return (X * sα - Y * cα, X * cα * sδ + Y * sα * sδ - Z * cδ)
end

"""
    _tycscan_weights(cpsi, spsi, w; r=0.2) -> (W, N)

The position-only estimator of the Tycho-2 scan design (SPEC.md): for transit
k with along-scan direction `u_k = (cpsi, spsi)` in (α*, δ), across-scan
`v_k = (−spsi, cpsi)` and weight `w_k`,

    M_k = w_k (u_k u_kᵀ + r v_k v_kᵀ),   N = Σ_k M_k,   W_k = N⁻¹ M_k

so that Σ_k W_k = I. Returns `W::Vector{SMatrix{2,2}}` and `N`.
"""
function _tycscan_weights(cpsi, spsi, w; r=_TYCSCAN_R)
    K = length(w)
    M = Vector{SMatrix{2,2,Float64,4}}(undef, K)
    for k in 1:K
        c, s = Float64(cpsi[k]), Float64(spsi[k])
        u = SVector(c, s)
        v = SVector(-s, c)
        M[k] = Float64(w[k]) * (u * u' + r * (v * v'))
    end
    N = sum(M)
    Ni = inv(N)
    return [Ni * Mk for Mk in M], N
end

_tycscan_col(cols, k::Symbol) = Float64.(collect(Tables.getcolumn(cols, k)))

"""
    tycho_scan_passes(ra, dec, orbits; h_deg=0.45) -> NamedTuple

The predicted Hipparcos star-mapper passes of a sky position `(ra, dec)`
[deg], one per Hipparcos orbit that crossed it: a Julia port of
`tycho_scan.passes` of the HipTyc catalogue's Tycho-2 scan design
(`tycho2_scan_design/v1`). `orbits` is that product's `orbits.parquet` (2,293
rows; any Tables.jl table with the columns `iorb, epoch, mx, my, mz, ex, ey,
ez, lam_lo, lam_hi, rate, earth_x, earth_y, earth_z`); `h_deg` is the field
half-width across scan (the file's metadata `h_deg`, 0.45°).

In orbit j the scan-circle pole moves along `z(λ) = normalise(m_j + λ e_j)`,
`λ ∈ [lam_lo_j, lam_hi_j]`; the star `s` is in the field while
`|s ⋅ z(λ)| < sin h`. Expected field transits `w_j = rate_j ×` (length of
that λ interval); along-scan direction `u = z × s`.

Returns `(; iorb, epoch, cpsi, spsi, w, earth_x, earth_y, earth_z)` with
`epoch` in Julian years from J1991.25 — the transit table
[`TychoLegacyObs`](@ref) takes for Tycho-only entries (`design_source ==
"scan_law"`).
"""
function tycho_scan_passes(ra::Real, dec::Real, orbits; h_deg::Real=0.45)
    cols = Tables.columns(orbits)
    c(k) = _tycscan_col(cols, k)
    mx, my, mz = c(:mx), c(:my), c(:mz)
    ex, ey, ez = c(:ex), c(:ey), c(:ez)
    lam_lo, lam_hi, rate = c(:lam_lo), c(:lam_hi), c(:rate)
    h = sind(h_deg)
    sα, cα = sincosd(ra)
    sδ, cδ = sincosd(dec)
    s = SVector(cδ * cα, cδ * sα, sδ)
    eα = SVector(-sα, cα, 0.0)
    eδ = SVector(-sδ * cα, -sδ * sα, cδ)
    keep = Int[]
    cpsi = Float64[]; spsi = Float64[]; w = Float64[]
    for j in eachindex(mx)
        m = SVector(mx[j], my[j], mz[j])
        e = SVector(ex[j], ey[j], ez[j])
        g0 = dot(m, s)
        g1 = dot(e, s)
        # |g0 + λ g1| < h  (the normalisation of z is ignored: |λ| < 0.03)
        flat = abs(g1) < 1e-12
        lo, hi = if flat
            abs(g0) < h ? (-Inf, Inf) : (Inf, -Inf)
        else
            a, b = (-h - g0) / g1, (h - g0) / g1
            minmax(a, b)
        end
        ov = max(min(hi, lam_hi[j]) - max(lo, lam_lo[j]), 0.0)
        ov > 0 || continue
        λ = clamp(-g0 / (flat ? 1.0 : g1), lam_lo[j], lam_hi[j])
        z = normalize(m + λ * e)
        u = normalize(cross(z, s))
        push!(keep, j)
        push!(cpsi, dot(u, eα))
        push!(spsi, dot(u, eδ))
        push!(w, rate[j] * ov)
    end
    pick(k) = c(k)[keep]
    return (; iorb=collect(Tables.getcolumn(cols, :iorb))[keep], epoch=pick(:epoch),
        cpsi, spsi, w, earth_x=pick(:earth_x), earth_y=pick(:earth_y), earth_z=pick(:earth_z))
end
export tycho_scan_passes

"""
    TychoLegacyObs(row; design, transits, target, blends=(), ref=Barycentre,
                   band=:Hp, blend_response=:tycho,
                   name="TycLegacy", variables=nothing)

A Tycho-2 observed position from the
[HipTyc catalogue](https://github.com/sefffal/HipTyc) (v0.4 or later, Gaia DR4
edition) — Tycho-2 calibrated against Gaia — used the catalogue's Recipe B way: for a fit that
models the Gaia data itself (e.g. with [`GaiaDR4AstromObs`](@ref)), so that
the Tycho-2 measurement is the whole datum. It is the alternative to
[`HipparcosLegacyObs`](@ref) for stars whose Hipparcos solution is unusable;
see [`legacy_early_epoch_obs`](@ref).

The datum is forward-modelled with the Tycho-2 **scan design**: the observed
position is a full-mission (1989.85–1993.21), equal-weight, position-only
average of the star-mapper transits, reduced to the published epochs
`epoch_ra`, `epoch_dec` with an a-priori proper motion. It is *not* a
measurement at the published epochs: the design's mean epochs are on median
0.32 yr (α*) and 0.26 yr (δ) earlier, and an orbit is averaged over the
transits (for P = 4–6 yr the averaged reflex is ~0.7 of the instantaneous one).

# Inputs

  * `row`: one row of the catalogue's `tycho2.parquet`, **v0.4 or later**
    (the row must carry `plx_gaia`). Columns read: `tyc`, `ra_obs`,
    `dec_obs`, `epoch_ra`, `epoch_dec`, `sigma_ra`, `sigma_dec`, `corr_radec`,
    `frame_dra`, `frame_ddec`, `frame_var_{aa,ad,dd}`, `plx_leak_q_{aa,ad,dd}`,
    `plx_gaia`, `pos_flag`, `flags`.
  * `design`: the entry's row of the scan design's `tycho2_design.parquet`
    (same `tyc`). Columns read: `tyc`, `design_source`, `E_{aa,ad,da,dd}`,
    `b_ra`, `b_dec`, `plx_removed`, `const_ra`, `const_dec`.
  * `transits`: the entry's transit table, any Tables.jl table with columns
    `epoch` (Julian years from J1991.25), `cpsi`, `spsi`, `n_transits` (or
    `w`), `earth_x`, `earth_y`, `earth_z` [au]:
      - `design_source == "hipparcos_scan_records"`: the rows of
        `hip_transits.parquet` with `hip == design.hip` (the star's own
        Hipparcos scan records, one row per orbit, rejected records included);
      - `design_source == "scan_law"`: [`tycho_scan_passes`](@ref)`(row.ra_obs,
        row.dec_obs, orbits)` with `orbits` = `orbits.parquet`.
    The constructor recomputes the design's epoch matrix `E` and leak vector
    `b` from `transits` and throws if they differ from `design`'s (a wrong or
    incomplete transit table).

The design files are the HipTyc catalogue's `tycho2_scan_design/v1` product
(`orbits.parquet` 0.3 MB, `hip_transits.parquet`, `tycho2_design.parquet`; see
its SPEC.md). With `using Parquet2` they and the row can be looked up from the
Tycho-2 identifier, downloading the files on first use (or from your own copies:
see [`hiptyc_row`](@ref) and [`tycho_scan_design`](@ref)):

```julia
using Octofitter, Parquet2
obs = TychoLegacyObs("2752-964-1"; target=:A)

# the same, step by step
row = hiptyc_row("2752-964-1")
(; design, transits) = tycho_scan_design(row)
obs = TychoLegacyObs(row; design, transits, target=:A)
```

# The datum

Two numbers, local-plane (gnomonic) offsets (α*, δ) [mas] about the observed
position `(ra_obs, dec_obs)`, with the frame term removed:

    y = (−frame_dra, −frame_ddec)

# The model

Transit k (one per Hipparcos orbit, ~25–45 per star) has epoch `t_k`,
along-scan direction `u_k = (cos ψ_k, sin ψ_k)`, across-scan `v_k`, and weight
`w_k` (number of field transits). With `r = 0.2`,

    M_k = w_k (u_k u_kᵀ + r v_k v_kᵀ),   N = Σ_k M_k,   W_k = N⁻¹ M_k

and the modelled datum is

    model = Σ_k W_k [ x(t_k) + ϖ P_k ] + const
    const = −plx_removed · b + (T − E) μ_ap         (the design's const_ra, const_dec)

with `x(t)` the photocentre's gnomonic position at `t` (the barycentre from
the system's **absolute frame**, propagated by PlanetOrbits with perspective
acceleration from `rv`, plus the blend-weighted offset `δx(t)`, projected
exactly about the datum origin: see [`_dr4_project`]), `ϖ` the system's
parallax on every draw, `P_k` the parallax displacement per unit parallax at
`t_k` (Earth position from the transit table), `E = Σ_k W_k t_k` the 2×2
epoch matrix, `b = Σ_k W_k P_k` the parallax leak vector, `T =
diag(epoch_ra, epoch_dec)`, `plx_removed` the parallax the Tycho-2 reduction
subtracted at each transit (Hipparcos-1997 for Hipparcos entries, 0 for
Tycho-only ones), and `μ_ap` the a-priori motion the reduction used to move
the position to the published epochs. Written against the Gaia linear path
this is SPEC.md's `d − frame + persp ~ N(Σ_k W_k Δ(t_k) + (E − T)(μ_Gaia −
μ_ap) − plx_removed b, Σ)`; the catalogue's `plx_leak_*` columns are *not*
used (the parallax enters through `P_k`), nor are `d_*`, `persp_*` and
`rv_sens_*`: perspective acceleration comes only from the model's `rv`. The sign
error of `persp_*` and `rv_sens_*` in HipTyc v0.4 therefore does not affect this
type, and rows of v0.4 and v0.5 give the same likelihood.

`δx` is the response of `target` + `blends` relative to `ref`, at each `t_k`:

    δx = r(target) + Σ_k β(ρ_k) f_k / (1 + Σ_j f_j) · (r(blend_k) − r(target))

with `f_k` the blend's flux ratio in `band` (bodies' `flux_<band>`, or this
observation's `fluxratio_tyc` variable), and `β(ρ)` the star-mapper's
blending response measured in the catalogue's write-up (1 below 0.3″, the table's
values to 2.5″, 0 beyond; the "P" column when `pos_flag == "P"`, else the
normal one). `blend_response=:photocentre` uses `β ≡ 1`. The scan design is
the single-star estimator; blended entries (`pos_flag` D/P, close pairs)
need this response table on top of it.

# Covariance

    Σ(ϖ) = C_cal + frame_var − ϖ_G² Q_cat + (ϖ − plx_removed)² Q_b

`C_cal` from `sigma_ra`, `sigma_dec`, `corr_radec` (the calibrated ellipse,
which includes the catalogue's leak-vector variance `ϖ_G² Q_cat` at the Gaia
parallax `ϖ_G = plx_gaia`, `Q_cat = plx_leak_q_*`; that term is removed),
and `Q_b = [2.5e-3 6e-5; 6e-5 8.3e-4]` the uncertainty of the design's leak
vector per unit parallax² (SPEC, scan-law level, used for own-record entries
too as the upper bound SPEC states). The error in `W` multiplies the parallax
left in the datum, `ϖ − plx_removed`, which is `ϖ` for Tycho-only entries.
Σ varies per draw; its log-determinant is evaluated in closed form (2×2).

# Limits (SPEC.md)

  * `μ_ap` is inferred, not documented: the reduction removed a motion close
    to the truth (Hipparcos-1997 for Hipparcos entries, Tycho-2 otherwise),
    but which one cannot be cleanly established; the term `(E − T)(μ_true −
    μ_ap)` is ~1 mas rms, larger for binaries with a perturbed Hipparcos or
    Tycho-2 proper motion.
  * Equal weight per field transit, one epoch per orbit.
  * Scan-law entries are less exact than own-record entries: the predicted
    transit set and weights carry an rms error of 0.06 yr in `E`, and the
    smeared prediction of a P ≈ 6 yr orbit is off by ~4–5% of its photocentre
    amplitude (scaling as ~ amplitude × 2π/P × 0.06 yr); own-record entries
    ~1–2.5%. This model error is not in Σ.
  * Blends need the response table above; the design alone is the
    single-star estimator.

# Flags

`flags & 32` (no five/six-parameter Gaia counterpart: no calibrated datum)
throws; `flags & 16` (several Gaia sources within 3″) warns.

# Frame

As for [`HipparcosLegacyObs`](@ref): the system's absolute frame is taken to
be the frame of the Gaia release the catalogue was calibrated against; there
is no frame-offset variable. The system must define a full absolute frame
(`plx, ra, dec, pmra, pmdec, rv, ref_epoch`) and `ref` must be `Barycentre`.
Catalog-convention data: `reduced_lighttime_free` is `true`.

# Variables

None by default. `fluxratio_tyc` (a tuple, one entry per blend) overrides the
bodies' `flux_<band>` variables.
"""
struct TychoLegacyObs{TTable,TTarget,TBlend,TRef,Band} <: AbstractObs
    table::TTable
    priors::Priors
    derived::Derived
    y::NTuple{2,Float64}            # datum [mas]
    Σ0::NTuple{3,Float64}           # (aa, ad, dd) of C_cal + frame_var − ϖ_G² Q_cat
    Q_b::NTuple{3,Float64}          # (aa, ad, dd) leak-vector uncertainty per unit plx²
    plx_removed::Float64            # [mas]
    t::Vector{Float64}              # transit epochs (MJD)
    W::Vector{SMatrix{2,2,Float64,4}}
    E::SMatrix{2,2,Float64,4}       # epoch matrix [Julian years]
    b::SVector{2,Float64}           # leak vector [mas/mas]
    cst::SVector{2,Float64}         # −plx_removed b + (T − E) μ_ap [mas]
    origin::NTuple{2,Float64}       # (ra_obs, dec_obs) [deg]
    basis::NTuple{9,Float64}
    epoch_ra::Float64               # published epochs [Julian years]
    epoch_dec::Float64
    plx_gaia::Float64
    photo_flag::Bool                # Tycho-2 pos_flag == "P"
    photocentre::Bool               # blend_response == :photocentre
    name::String
    target::TTarget
    blends::TBlend
    ref::TRef
    tyc::String
    flags::Int
    design_source::String
end

export TychoLegacyObs

likelihoodname(obs::TychoLegacyObs) = obs.name
refspecs(obs::TychoLegacyObs) = (obs.target, obs.blends..., obs.ref)
_refdesc(obs::TychoLegacyObs) = _blend_refdesc(obs.target, obs.blends, obs.ref)
epochs(obs::TychoLegacyObs) = obs.t

_tycleg_jyear2mjd(y) = hipparcos_catalog_epoch_mjd + (y - 1991.25) * julian_year
_tycleg_str(row, k) = hasproperty(row, k) && !ismissing(getproperty(row, k)) ?
    strip(string(getproperty(row, k))) : ""

function TychoLegacyObs(row;
        design,
        transits,
        target,
        blends=(),
        ref=Barycentre,
        band::Symbol=:Hp,
        blend_response::Symbol=:tycho,
        name::AbstractString="TycLegacy",
        variables::Union{Nothing,Tuple{Priors,Derived}}=nothing,
    )
    g(k) = _hipleg_get(row, k)
    gd(k) = _hipleg_get(design, k)
    blend_response in (:tycho, :photocentre) || error(
        "TychoLegacyObs: blend_response must be :tycho or :photocentre, got :$blend_response.")
    tyc = _tycleg_str(row, :tyc)

    flags = hasproperty(row, :flags) && !ismissing(row.flags) ? Int(row.flags) : 0
    flags & 32 != 0 && error(
        "TychoLegacyObs: Tycho-2 $tyc has flag 32 (no five/six-parameter Gaia counterpart): the catalogue has no calibrated datum for it.")
    flags & 16 != 0 && @warn "TychoLegacyObs: Tycho-2 $tyc has flag 16: more than one Gaia source within 3″; the Tycho-2 position may include a neighbour (add it as a blend)."

    hasproperty(row, :plx_gaia) || error(
        "TychoLegacyObs: the row has no `plx_gaia` column; this model needs tycho2.parquet from HipTyc v0.4 or later.")
    ϖG = ismissing(row.plx_gaia) || isnan(g(:plx_gaia)) ? 0.0 : g(:plx_gaia)   # 0 was used where NaN

    # --- the scan design
    _tycleg_str(design, :tyc) == tyc || error(
        "TychoLegacyObs: `design` is for Tycho-2 $(_tycleg_str(design, :tyc)), the row is $tyc.")
    source = _tycleg_str(design, :design_source)
    cols = Tables.columns(transits)
    names_ = Tables.columnnames(cols)
    tcol(k) = _tycscan_col(cols, k)
    wk = :n_transits in names_ ? :n_transits : :w
    ty = tcol(:epoch)
    isempty(ty) && error("TychoLegacyObs: Tycho-2 $tyc: the transit table is empty.")
    W, _ = _tycscan_weights(tcol(:cpsi), tcol(:spsi), tcol(wk))
    ra_obs, dec_obs = g(:ra_obs), g(:dec_obs)
    X, Y, Z = tcol(:earth_x), tcol(:earth_y), tcol(:earth_z)
    P = [SVector(_tycscan_parallax(ra_obs, dec_obs, X[k], Y[k], Z[k])) for k in eachindex(X)]
    E = sum(W[k] * (ty[k] + 1991.25) for k in eachindex(W))
    b = sum(W[k] * P[k] for k in eachindex(W))
    Ed = SMatrix{2,2}(gd(:E_aa), gd(:E_da), gd(:E_ad), gd(:E_dd))
    bd = SVector(gd(:b_ra), gd(:b_dec))
    maximum(abs, E - Ed) < 1e-4 && maximum(abs, b - bd) < 1e-4 || error("""
        TychoLegacyObs: Tycho-2 $tyc: the transit table does not reproduce the design row \
        (E = $(E) vs $(Ed), b = $(b) vs $(bd)). design_source = "$source": pass \
        $(source == "scan_law" ? "tycho_scan_passes(row.ra_obs, row.dec_obs, orbits)" :
          "the hip_transits.parquet rows with hip == design.hip (all of them)").""")
    plx_removed = gd(:plx_removed)
    cst = SVector(gd(:const_ra), gd(:const_dec))

    # --- covariance
    sa, sd, ρ = g(:sigma_ra), g(:sigma_dec), g(:corr_radec)
    _hipleg_check("TychoLegacyObs: Tycho-2 $tyc",
        [k => g(k) for k in (:ra_obs, :dec_obs, :sigma_ra, :sigma_dec, :corr_radec, :frame_dra,
            :frame_ddec, :frame_var_aa, :plx_leak_q_aa)])
    fv = (g(:frame_var_aa), g(:frame_var_ad), g(:frame_var_dd))
    Qc = (g(:plx_leak_q_aa), g(:plx_leak_q_ad), g(:plx_leak_q_dd))
    C = (sa^2 + fv[1], ρ * sa * sd + fv[2], sd^2 + fv[3])
    Σ0 = (C[1] - ϖG^2 * Qc[1], C[2] - ϖG^2 * Qc[2], C[3] - ϖG^2 * Qc[3])
    Σ0[1] > 0 && Σ0[3] > 0 && Σ0[1] * Σ0[3] > Σ0[2]^2 || error(
        "TychoLegacyObs: Tycho-2 $tyc: σ² + frame_var − plx_gaia² Q is not positive definite (plx_gaia = $ϖG).")

    y = (-g(:frame_dra), -g(:frame_ddec))
    origin = (ra_obs, dec_obs)
    basis = _dr4_tangent_basis(origin...)
    tmjd = hipparcos_catalog_epoch_mjd .+ ty .* julian_year
    table = Table(; quantity=[:ra, :dec], value=collect(y), σ=sqrt.([C[1], C[3]]),
        epoch=[_tycleg_jyear2mjd(E[1, 1]), _tycleg_jyear2mjd(E[2, 2])])

    pflag = _tycleg_str(row, :pos_flag) == "P"

    if isnothing(variables)
        variables = (Priors(), Derived())
    end
    (priors, derived) = variables
    targetspec = refspec(target)
    blendspecs = map(refspec, Tuple(blends))
    refspec_ = refspec(ref)
    return TychoLegacyObs{typeof(table),typeof(targetspec),typeof(blendspecs),
        typeof(refspec_),band}(
        table, priors, derived, y, Σ0, _TYCSCAN_QB, plx_removed, tmjd, W, E, b, cst,
        origin, basis, g(:epoch_ra), g(:epoch_dec), ϖG, pflag,
        blend_response === :photocentre, String(name), targetspec, blendspecs,
        refspec_, String(tyc), flags, String(source))
end

function check_siblings(obs::TychoLegacyObs, @nospecialize(all_obs), ctx)
    :ra in ctx.framevars || error("""
        System $(ctx.name): TychoLegacyObs "$(obs.name)" needs an absolute frame \
        (`plx, ra, dec, pmra, pmdec, rv, ref_epoch` in the system block): its datum is \
        an absolute Tycho-2 position in the Gaia frame, compared with the system \
        barycentre propagated to ~1991.""")
    obs.ref isa BarycentreSpec{()} || error("""
        System $(ctx.name): TychoLegacyObs "$(obs.name)" has `ref=$(obs.ref)`; the \
        absolute frame describes the whole-system barycentre, so use `ref=Barycentre`.""")
    return nothing
end

# Star-mapper blending response (HipTyc write-up, "Close pairs and bright neighbours"): offset of the Tycho-2
# position from the primary towards the secondary, in units of the linear
# photocentre prediction, at the bin centres; 1 inside 0.3″, 0 beyond 2.5″.
const _TYC_BLEND_SEP = (0.3, 0.375, 0.525, 0.7, 0.95, 1.3, 2.0, 2.5)          # arcsec
const _TYC_BLEND_NORMAL = (1.0, 0.84, 0.75, 0.44, -0.05, 0.13, 0.03, 0.0)
const _TYC_BLEND_P = (1.0, 0.92, 0.82, 0.66, 0.41, 0.13, 0.05, 0.0)

@inline function _tyc_blend_beta(ρ_arcsec, photo::Bool)
    v = photo ? _TYC_BLEND_P : _TYC_BLEND_NORMAL
    s = _TYC_BLEND_SEP
    ρ_arcsec <= s[1] && return one(ρ_arcsec) * v[1]
    ρ_arcsec >= s[end] && return zero(ρ_arcsec)
    @inbounds for j in 1:length(s)-1
        if ρ_arcsec < s[j+1]
            w = (ρ_arcsec - s[j]) / (s[j+1] - s[j])
            return v[j] + w * (v[j+1] - v[j])
        end
    end
    return zero(ρ_arcsec)
end

# Photocentre offset (mas) of target+blends relative to `reference` at one
# solution.
@inline function _tycleg_offset(obs::TychoLegacyObs, sol, targetref, reference,
                                blends::NTuple{N}, f::NTuple{N}, active, ::Type{T}) where {N,T}
    x = T(raoff(sol, targetref, reference))
    y = T(decoff(sol, targetref, reference))
    N == 0 && return x, y
    ftot = one(T)
    for k in 1:N
        ftot += f[k]
    end
    for k in 1:N
        active[k] || continue
        dx = raoff(sol, blends[k], targetref)
        dy = decoff(sol, blends[k], targetref)
        β = obs.photocentre ? one(T) :
            _tyc_blend_beta(sqrt(dx * dx + dy * dy) / 1000, obs.photo_flag)
        w = β * f[k] / ftot
        x += w * dx
        y += w * dy
    end
    return x, y
end

@inline _tycleg_pos(sol::PlanetOrbits._AbsSol) = frame_position(sol)
@noinline _tycleg_pos(@nospecialize sol) = error(
    "TychoLegacyObs needs a system with a full absolute frame " *
    "(`plx, ra, dec, pmra, pmdec, rv, ref_epoch`).")

"""
    _tycleg_model(obs, ctx, T) -> NTuple{2}

The modelled datum `Σ_k W_k [x(t_k) + ϖ P_k] + const` (α*, δ) [mas]; the
parallax part is summed as `ϖ b` (`b = Σ_k W_k P_k`).
"""
function _tycleg_model(obs::TychoLegacyObs{<:Any,<:Any,<:Any,<:Any,Band},
                       ctx::ObsContext, ::Type{T}) where {Band,T}
    sys = ctx.system
    targetref = ref(ctx, obs.target)
    reference = ref(ctx, obs.ref)
    blends = resolverefs(ctx, obs.blends)
    bidx = map(c -> c.idx, blends)
    masses = sys.masses
    active = map(c -> !iszero(PlanetOrbits._primal(masses[c.idx])), blends)
    f = _g23h_fluxratios(ctx.θ_obs, :fluxratio_tyc, Val(Band), sys,
        targetref.idx, bidx, active, T)
    static = _g23h_static_source(reference, targetref) && !any(active)
    ϖ = T(ctx.θ_system.plx)

    mα = zero(T)
    mδ = zero(T)
    @inbounds for k in eachindex(obs.W)
        sol = solutionat(ctx, k)
        x, y = static ? (zero(T), zero(T)) :
            _tycleg_offset(obs, sol, targetref, reference, blends, f, active, T)
        ξ, η = _dr4_project(_tycleg_pos(sol), x, y, obs.basis)
        Wk = obs.W[k]
        mα += Wk[1, 1] * ξ + Wk[1, 2] * η
        mδ += Wk[2, 1] * ξ + Wk[2, 2] * η
    end
    return (mα + ϖ * obs.b[1] + obs.cst[1], mδ + ϖ * obs.b[2] + obs.cst[2])
end

# (aa, ad, dd) of Σ at parallax ϖ.
@inline function _tycleg_cov(obs::TychoLegacyObs, ϖ)
    q = (ϖ - obs.plx_removed)^2
    return (obs.Σ0[1] + q * obs.Q_b[1], obs.Σ0[2] + q * obs.Q_b[2], obs.Σ0[3] + q * obs.Q_b[3])
end

"""
    simulate(obs::TychoLegacyObs, ctx) -> NamedTuple

`model` (the modelled datum), `resid` (`y − model`), `chi2`, and `Σ` (the
covariance at the draw's parallax).
"""
function simulate(obs::TychoLegacyObs, ctx::ObsContext)
    T = _system_number_type(ctx.θ_system)
    m = _tycleg_model(obs, ctx, T)
    r = collect(obs.y) .- collect(m)
    a, b, d = _tycleg_cov(obs, T(ctx.θ_system.plx))
    Σ = [a b; b d]
    return (; model=collect(m), resid=r, chi2=dot(r, Σ \ r), Σ)
end

function ln_like(obs::TychoLegacyObs, ctx::ObsContext)
    T = _system_number_type(ctx.θ_system)
    m = _tycleg_model(obs, ctx, T)
    r1 = obs.y[1] - m[1]
    r2 = obs.y[2] - m[2]
    a, b, d = _tycleg_cov(obs, T(ctx.θ_system.plx))
    det = a * d - b * b
    q = (d * r1 * r1 - 2 * b * r1 * r2 + a * r2 * r2) / det
    ll = -log(T(2π)) - log(det) / 2 - q / 2
    return isnan(ll) ? convert(T, -Inf) : ll
end

function generate_from_params(obs::TychoLegacyObs{TT,TA,TB,TR,Band},
                              ctx::ObsContext; add_noise) where {TT,TA,TB,TR,Band}
    s = simulate(obs, ctx)
    m = Float64.(s.model)
    if add_noise
        m .+= cholesky(Symmetric(Float64.(s.Σ))).L * randn(2)
    end
    y = (m[1], m[2])
    table = Table(obs.table; value=collect(y))
    return TychoLegacyObs{typeof(table),TA,TB,TR,Band}(
        table, obs.priors, obs.derived, y, obs.Σ0, obs.Q_b, obs.plx_removed, obs.t,
        obs.W, obs.E, obs.b, obs.cst, obs.origin, obs.basis, obs.epoch_ra,
        obs.epoch_dec, obs.plx_gaia, obs.photo_flag, obs.photocentre, obs.name,
        obs.target, obs.blends, obs.ref, obs.tyc, obs.flags, obs.design_source)
end

# Tycho-2 is catalog-convention data (the same light-time-free standard
# model as Hipparcos, ESA 1997 Vol. 1 Sect. 1.5.5).
reduced_lighttime_free(::Type{<:TychoLegacyObs}) = true

"""
    legacy_early_epoch_obs(hiprow, tycho_rows=nothing; target, design=nothing,
                           transits=nothing, kwargs...)

The early-epoch observation the HipTyc catalogue recommends for one star,
from its `hipparcos.parquet` row's `early_epoch_use`:

  * `"hipparcos"` → [`HipparcosLegacyObs`](@ref)`(hiprow; target, kwargs...)`;
  * `"tycho2"`    → [`TychoLegacyObs`](@ref)`(row; design, transits, target,
    kwargs...)` on the `tycho2.parquet` row whose `tyc ==
    hiprow.tyc_recommended`. `tycho_rows` is that row itself, or any iterable
    of rows to search; `design` and `transits` are its scan design (see
    [`TychoLegacyObs`](@ref)) and are required on this branch only;
  * `"none"`      → `nothing`.

`kwargs` are passed to the chosen constructor (so pass only those it takes).
"""
function legacy_early_epoch_obs(hiprow, tycho_rows=nothing; target,
                                design=nothing, transits=nothing, kwargs...)
    use = strip(string(getproperty(hiprow, :early_epoch_use)))
    if use == "hipparcos"
        return HipparcosLegacyObs(hiprow; target, kwargs...)
    elseif use == "tycho2"
        isnothing(tycho_rows) && error(
            "legacy_early_epoch_obs: HIP $(hiprow.hip) recommends Tycho-2 row $(hiprow.tyc_recommended); pass `tycho_rows`.")
        want = strip(string(hiprow.tyc_recommended))
        tr = if hasproperty(tycho_rows, :tyc) && !(getproperty(tycho_rows, :tyc) isa AbstractVector)
            tycho_rows
        else
            i = findfirst(r -> strip(string(r.tyc)) == want, collect(tycho_rows))
            isnothing(i) && error("legacy_early_epoch_obs: Tycho-2 row $want not found.")
            collect(tycho_rows)[i]
        end
        strip(string(tr.tyc)) == want || error(
            "legacy_early_epoch_obs: given Tycho-2 row $(tr.tyc), but HIP $(hiprow.hip) recommends $want.")
        (isnothing(design) || isnothing(transits)) && error(
            "legacy_early_epoch_obs: HIP $(hiprow.hip) uses Tycho-2 $want; pass its scan design (`design`, `transits`).")
        return TychoLegacyObs(tr; design, transits, target, kwargs...)
    elseif use == "none"
        return nothing
    else
        error("legacy_early_epoch_obs: unknown early_epoch_use = \"$use\".")
    end
end
export legacy_early_epoch_obs
