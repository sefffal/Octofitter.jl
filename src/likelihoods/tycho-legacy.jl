# ---------------------------------------------------
# Tycho-2 positions from the Astrometric Legacy Catalogue
#
# The companion of `HipparcosLegacyObs` for the catalogue's `tycho2.parquet`:
# the early-epoch measurement for stars whose Hipparcos solution is not a
# plain single-star five-parameter one (`early_epoch_use == "tycho2"` in
# `hipparcos.parquet`), and for the 2.3 million Tycho-only stars.
#
# The recipe is WRITEUP §11.6 (with §10.4 for the neglected parallax, §10.5
# for the blending response, §10.6 for the frame), used the Recipe B way
# (§11.4): Gaia is modelled at the epoch level elsewhere, so the Tycho-2
# observed position alone is the datum and Gaia is not data here. Tycho-2 has
# no per-transit data, so there is no operator H: a companion enters as the
# (blend-weighted) photocentre offset at the Tycho-2 mean epochs.
# ---------------------------------------------------

"""
    TychoLegacyObs(row; target, blends=(), ref=Barycentre, band=:Hp,
                   blend_response=:tycho, leak_variance=:model,
                   plx_gaia=nothing, gaia_epoch=2017.5,
                   name="TycLegacy", variables=nothing)

A Tycho-2 observed position from the Astrometric Legacy Catalogue — Tycho-2
calibrated against Gaia — used the catalogue's Recipe B way: for a fit that
models the Gaia data itself (e.g. with [`GaiaDR4AstromObs`](@ref)), so that
the Tycho-2 measurement is the whole datum. It is the alternative to
[`HipparcosLegacyObs`](@ref) for stars whose Hipparcos solution is unusable;
see [`legacy_early_epoch_obs`](@ref).

`row` is one row of the catalogue's `tycho2.parquet` (a `NamedTuple`, a
`DataFrameRow`, …). The columns read are `tyc`, `ra_obs`, `dec_obs`,
`epoch_ra`, `epoch_dec`, `sigma_ra`, `sigma_dec`, `corr_radec`,
`frame_dra`, `frame_ddec`, `frame_var_{aa,ad,dd}`, `plx_leak_ra`,
`plx_leak_dec`, `plx_leak_q_{aa,ad,dd}`, `plx_leak_offset_{ra,dec}` (0 if
absent), `pos_flag`, `flags`, and — to recover the Gaia parallax the
shipped σ's were built with — `d_ra`, `d_dec`, `dpm_g_tg_ra`, `dpm_g_tg_dec`.

# The datum

Two rows, α* at `epoch_ra` and δ at `epoch_dec` (Julian years), as
local-plane (gnomonic) offsets [mas] about the observed position
`(ra_obs, dec_obs)`, with the frame term removed:

    y = (−frame_dra, −frame_ddec)

# The model

    model_α* = ξ(barycentre(epoch_ra)  ⊕ δx) + ϖ · plx_leak_ra  + plx_leak_offset_ra
    model_δ  = η(barycentre(epoch_dec) ⊕ δx) + ϖ · plx_leak_dec + plx_leak_offset_dec

The barycentre comes from the system's **absolute frame**, propagated by
PlanetOrbits (perspective acceleration from the system's `rv` included), and
is projected exactly about the datum origin together with the photocentre
offset `δx` (`⊕`: see [`_dr4_project`]). `ϖ` is the system's parallax: the
Tycho-2 reduction did not solve for parallax for Tycho-only stars, so the
observed position carries `ϖ × plx_leak` (WRITEUP §10.4); the leak is 0 for
entries with a Hipparcos number.

`δx` is the response of `target` + `blends` relative to `ref`, evaluated at
the instant of each mean epoch:

    δx = r(target) + Σ_k β(ρ_k) f_k / (1 + Σ_j f_j) · (r(blend_k) − r(target))

with `f_k` the blend's flux ratio in `band` (bodies' `flux_<band>`, or this
observation's `fluxratio_tyc` variable), and `β(ρ)` the star-mapper's
blending response measured in WRITEUP §10.5 (1 below 0.3″, the table's
values to 2.5″, 0 beyond; the "P" column when `pos_flag == "P"`, else the
normal one). `blend_response=:photocentre` uses `β ≡ 1`.

**Approximation — no epoch smearing.** A Tycho-2 position is a mean over
~3.2 yr of transits (1989.9–1993.2), not an instantaneous one. The model uses
the instantaneous offset at the mean epoch; the error is ≈ ½ |d²δx/dt²| ·
Var(t_transit) ≤ 2π² (σ_t/P)² · |δx| per axis for a circular orbit of
period P, with σ_t ≈ 0.95 yr the rms spread of the transits — ≲ 7% of the
reflex for P = 15 yr, ≲ 2% for P = 30 yr, ≲ 0.7% for P = 50 yr. Below
P ≈ 10 yr it is not adequate (the reflex partly averages out); compare with
the Tycho-2 σ (≥ 5 mas).

# Covariance

    Σ(ϖ) = C_cal + frame_var − ϖ_G² Q + ϖ² Q

`C_cal` from `sigma_ra`, `sigma_dec`, `corr_radec` (already the 90°-rotated,
scaled, neighbour-inflated calibrated ellipse, including the leak-vector
uncertainty `ϖ_G² Q` at the Gaia parallax `ϖ_G`), `Q = plx_leak_q_*`.
`leak_variance=:model` (default) swaps `ϖ_G² Q` for `ϖ² Q` with the model's
parallax, as the catalogue README prescribes — Σ then varies per draw, and
its log-determinant is evaluated in closed form (2×2, AD-friendly).
`leak_variance=:gaia` keeps the shipped `C_cal` (fixed Σ). The Tycho-2
calibrated errors carry no Gaia term (WRITEUP §11.6: "the propagated Gaia
error is not included"), so there is no `(k²−1)·gaia_c` term as in Recipe B
for Hipparcos.

`ϖ_G` is not a column of `tycho2.parquet`. Unless `plx_gaia` is given, it is
recovered from the catalogue's own identity
`dpm_g_tg = (d − frame − ϖ_G · plx_leak) / (gaia_epoch − epoch)` on the
coordinate with the larger leak. It is only needed when `Q ≠ 0`.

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
struct TychoLegacyObs{TTable,TTarget,TBlend,TRef,Band,TΣ} <: AbstractObs
    table::TTable
    priors::Priors
    derived::Derived
    y::NTuple{2,Float64}            # datum [mas]
    Σ::TΣ                           # Σ at the Gaia parallax (shipped σ + frame)
    Σinv::Matrix{Float64}           # its inverse (leak_variance=:gaia)
    lognorm::Float64                # its −½(2 log 2π + log det)
    Σ0::NTuple{3,Float64}           # (aa, ad, dd) of Σ − ϖ_G² Q
    Q::NTuple{3,Float64}            # (aa, ad, dd) of plx_leak_q
    leak::NTuple{2,Float64}         # plx_leak_{ra,dec} [mas/mas]
    leak_offset::NTuple{2,Float64}  # plx_leak_offset_{ra,dec} [mas]
    model_leak_var::Bool
    origin::NTuple{2,Float64}       # (ra_obs, dec_obs) [deg]
    basis::NTuple{9,Float64}
    epoch_ra::Float64               # MJD
    epoch_dec::Float64              # MJD
    plx_gaia::Float64
    photo_flag::Bool                # Tycho-2 pos_flag == "P"
    photocentre::Bool               # blend_response == :photocentre
    name::String
    target::TTarget
    blends::TBlend
    ref::TRef
    tyc::String
    flags::Int
end

export TychoLegacyObs

likelihoodname(obs::TychoLegacyObs) = obs.name
refspecs(obs::TychoLegacyObs) = (obs.target, obs.blends..., obs.ref)
_refdesc(obs::TychoLegacyObs) = _blend_refdesc(obs.target, obs.blends, obs.ref)
epochs(obs::TychoLegacyObs) = [obs.epoch_ra, obs.epoch_dec]

_tycleg_jyear2mjd(y) = hipparcos_catalog_epoch_mjd + (y - 1991.25) * julian_year

_tycleg_getor(row, k::Symbol, default) =
    hasproperty(row, k) && !ismissing(getproperty(row, k)) ? Float64(getproperty(row, k)) : default

function TychoLegacyObs(row;
        target,
        blends=(),
        ref=Barycentre,
        band::Symbol=:Hp,
        blend_response::Symbol=:tycho,
        leak_variance::Symbol=:model,
        plx_gaia::Union{Nothing,Real}=nothing,
        gaia_epoch::Real=2017.5,
        name::AbstractString="TycLegacy",
        variables::Union{Nothing,Tuple{Priors,Derived}}=nothing,
    )
    g(k) = _hipleg_get(row, k)
    blend_response in (:tycho, :photocentre) || error(
        "TychoLegacyObs: blend_response must be :tycho or :photocentre, got :$blend_response.")
    leak_variance in (:model, :gaia) || error(
        "TychoLegacyObs: leak_variance must be :model or :gaia, got :$leak_variance.")

    sa, sd, ρ = g(:sigma_ra), g(:sigma_dec), g(:corr_radec)
    fv = (g(:frame_var_aa), g(:frame_var_ad), g(:frame_var_dd))
    C = Symmetric([sa^2 + fv[1] ρ*sa*sd + fv[2]; ρ*sa*sd + fv[2] sd^2 + fv[3]])
    F = cholesky(C)   # throws on a non-positive-definite block
    lognorm = -0.5 * (2 * log(2π) + logdet(F))
    Σinv = Matrix(inv(F))

    leak = (g(:plx_leak_ra), g(:plx_leak_dec))
    Q = (_tycleg_getor(row, :plx_leak_q_aa, 0.0), _tycleg_getor(row, :plx_leak_q_ad, 0.0),
         _tycleg_getor(row, :plx_leak_q_dd, 0.0))
    offs = (_tycleg_getor(row, :plx_leak_offset_ra, 0.0), _tycleg_getor(row, :plx_leak_offset_dec, 0.0))

    ep_ra, ep_dec = g(:epoch_ra), g(:epoch_dec)
    ϖG = if !isnothing(plx_gaia)
        Float64(plx_gaia)
    elseif all(iszero, Q)
        0.0           # not needed
    else
        # dpm_g_tg = (d − frame − ϖ_G leak) / (T_G − epoch)  (catalogue README)
        useα = abs(leak[1]) >= abs(leak[2])
        d, fr, dpm, l, ep = useα ?
            (g(:d_ra), g(:frame_dra), g(:dpm_g_tg_ra), leak[1], ep_ra) :
            (g(:d_dec), g(:frame_ddec), g(:dpm_g_tg_dec), leak[2], ep_dec)
        v = (d - fr - dpm * (gaia_epoch - ep)) / l
        isfinite(v) || error(
            "TychoLegacyObs: cannot recover the Gaia parallax from the row (no Gaia counterpart or zero leak); pass `plx_gaia`.")
        v
    end
    Σ0 = (C[1, 1] - ϖG^2 * Q[1], C[1, 2] - ϖG^2 * Q[2], C[2, 2] - ϖG^2 * Q[3])
    Σ0[1] > 0 && Σ0[3] > 0 && Σ0[1] * Σ0[3] > Σ0[2]^2 || error(
        "TychoLegacyObs: σ² − ϖ_G² Q is not positive definite (ϖ_G = $ϖG); check `plx_gaia`.")

    y = (-g(:frame_dra), -g(:frame_ddec))
    origin = (g(:ra_obs), g(:dec_obs))
    basis = _dr4_tangent_basis(origin...)
    mjd_ra, mjd_dec = _tycleg_jyear2mjd(ep_ra), _tycleg_jyear2mjd(ep_dec)
    table = Table(; quantity=[:ra, :dec], value=collect(y), σ=sqrt.(diag(C)),
        epoch=[mjd_ra, mjd_dec])

    pflag = hasproperty(row, :pos_flag) && !ismissing(row.pos_flag) ?
        strip(string(row.pos_flag)) == "P" : false
    flags = hasproperty(row, :flags) && !ismissing(row.flags) ? Int(row.flags) : 0
    tyc = hasproperty(row, :tyc) ? string(row.tyc) : ""

    if isnothing(variables)
        variables = (Priors(), Derived())
    end
    (priors, derived) = variables
    targetspec = refspec(target)
    blendspecs = map(refspec, Tuple(blends))
    refspec_ = refspec(ref)
    return TychoLegacyObs{typeof(table),typeof(targetspec),typeof(blendspecs),
        typeof(refspec_),band,typeof(C)}(
        table, priors, derived, y, C, Σinv, lognorm, Σ0, Q, leak, offs,
        leak_variance === :model, origin, basis, mjd_ra, mjd_dec, ϖG, pflag,
        blend_response === :photocentre, String(name), targetspec, blendspecs,
        refspec_, tyc, flags)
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

# Star-mapper blending response (WRITEUP §10.5): offset of the Tycho-2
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

The modelled datum (α* at `epoch_ra`, δ at `epoch_dec`) [mas].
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

    sra = solutionat(ctx, 1)
    sdec = solutionat(ctx, 2)
    xa, ya = static ? (zero(T), zero(T)) :
        _tycleg_offset(obs, sra, targetref, reference, blends, f, active, T)
    xd, yd = static ? (zero(T), zero(T)) :
        _tycleg_offset(obs, sdec, targetref, reference, blends, f, active, T)
    ξ, _ = _dr4_project(_tycleg_pos(sra), xa, ya, obs.basis)
    _, η = _dr4_project(_tycleg_pos(sdec), xd, yd, obs.basis)
    return (ξ + ϖ * obs.leak[1] + obs.leak_offset[1],
            η + ϖ * obs.leak[2] + obs.leak_offset[2])
end

# (aa, ad, dd) of Σ at parallax ϖ.
@inline function _tycleg_cov(obs::TychoLegacyObs, ϖ)
    if obs.model_leak_var
        ϖ2 = ϖ * ϖ
        return (obs.Σ0[1] + ϖ2 * obs.Q[1], obs.Σ0[2] + ϖ2 * obs.Q[2], obs.Σ0[3] + ϖ2 * obs.Q[3])
    else
        return (one(ϖ) * obs.Σ[1, 1], one(ϖ) * obs.Σ[1, 2], one(ϖ) * obs.Σ[2, 2])
    end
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

function generate_from_params(obs::TychoLegacyObs{TT,TA,TB,TR,Band,TΣ},
                              ctx::ObsContext; add_noise) where {TT,TA,TB,TR,Band,TΣ}
    s = simulate(obs, ctx)
    m = Float64.(s.model)
    if add_noise
        m .+= cholesky(Symmetric(Float64.(s.Σ))).L * randn(2)
    end
    y = (m[1], m[2])
    table = Table(obs.table; value=collect(y))
    return TychoLegacyObs{typeof(table),TA,TB,TR,Band,TΣ}(
        table, obs.priors, obs.derived, y, obs.Σ, obs.Σinv, obs.lognorm, obs.Σ0,
        obs.Q, obs.leak, obs.leak_offset, obs.model_leak_var, obs.origin, obs.basis,
        obs.epoch_ra, obs.epoch_dec, obs.plx_gaia, obs.photo_flag, obs.photocentre,
        obs.name, obs.target, obs.blends, obs.ref, obs.tyc, obs.flags)
end

# Tycho-2 is catalog-convention data (the same light-time-free standard
# model as Hipparcos, ESA 1997 Vol. 1 Sect. 1.5.5).
reduced_lighttime_free(::Type{<:TychoLegacyObs}) = true

"""
    legacy_early_epoch_obs(hiprow, tycho_rows=nothing; target, kwargs...)

The early-epoch observation the Legacy catalogue recommends for one star,
from its `hipparcos.parquet` row's `early_epoch_use` (dr4/v0.3):

  * `"hipparcos"` → [`HipparcosLegacyObs`](@ref)`(hiprow; target, kwargs...)`;
  * `"tycho2"`    → [`TychoLegacyObs`](@ref) on the `tycho2.parquet` row whose
    `tyc == hiprow.tyc_recommended`. `tycho_rows` is that row itself, or any
    iterable of rows to search;
  * `"none"`      → `nothing`.

`kwargs` are passed to the chosen constructor (so pass only those it takes).
"""
function legacy_early_epoch_obs(hiprow, tycho_rows=nothing; target, kwargs...)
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
        return TychoLegacyObs(tr; target, kwargs...)
    elseif use == "none"
        return nothing
    else
        error("legacy_early_epoch_obs: unknown early_epoch_use = \"$use\".")
    end
end
export legacy_early_epoch_obs
