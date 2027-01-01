# ---------------------------------------------------
# Hipparcos positions from the HipTyc catalogue (Recipe B)
#
# HipTyc (github.com/sefffal/HipTyc, formerly the Astrometric Legacy Catalogue)
# calibrates the Hipparcos 2007 solution against a Gaia release: a frame term
# per star, a per-abscissa error floor, and an error scale for the propagated
# Gaia covariance. "Recipe B" of its write-up is the use for a fit that
# models Gaia at the epoch level (DR4): the Hipparcos measurement alone
# is the datum, and Gaia is not data in these rows.
#
# This observation is that recipe. The datum is the Hipparcos position (and,
# optionally, proper motion) in the Gaia frame; the model is the system's
# barycentre, propagated rigorously by PlanetOrbits to the datum epoch, plus
# the 2007 reduction's linear response to the photocentre's along-scan
# excursion at the real Hipparcos transits — the operator H of the write-up,
# rebuilt from the same IAD `HipparcosIADObs` reads, and the BINARYS grating
# response of the target and its blends from `_hippacentre!`.
#
# What it shares with `HipparcosIADObs`: the IAD loader, the target/blends/ref
# conventions and Hp flux-ratio lookup, and the grating response. What it does
# not: there are no free five-parameter frame offsets. The catalogue has
# already put Hipparcos on the Gaia frame, and the system's absolute frame is
# that frame (see "Frame" below), so the absolute position *is* information
# here — that is the point of the catalogue.
# ---------------------------------------------------

"""
    HipparcosLegacyObs(row; target, blends=(), ref=Barycentre, kG,
                       pm_rows=false, hip_id=row.hip, iad=nothing,
                       catalog=nothing, name="HipLegacy", variables=nothing)

A Hipparcos position (optionally with its proper motion) from the
[HipTyc catalogue](https://github.com/sefffal/HipTyc) (v0.4 or later, Gaia DR4
edition) — Hipparcos 2007 calibrated against Gaia — used
the catalogue's "Recipe B" way: for a fit that models the Gaia data itself
(e.g. with [`GaiaDR4AstromObs`](@ref)), so that the Hipparcos measurement is
the whole datum.

`row` is one row of the catalogue's `hipparcos.parquet`: anything whose
columns are reachable with `getproperty` (a `NamedTuple`, a
`DataFrameRow`, a row from `Tables.rows`). The columns read are `hip`,
`ra_gaiaframe`, `dec_gaiaframe`, `pmra_hip`, `pmdec_hip`, `t_star`,
`frame_var_{aa,ad,dd}`, `gaia_c_{aa,ad,dd}`, `gaia_c_floor`, `gaia_k_mag`,
and either `hip_c_{aa,ad,dd}` (2 rows) or the `hip_cov_*` 4×4
(ra, dec, pmra, pmdec) block, `frame_dpmra`, `frame_dpmdec` and `frame_pm_var_{aa,ad,dd}` (4 rows).
With `using Parquet2`, `HipparcosLegacyObs(hip; target)` with a HIP number looks
the row up for you ([`hiptyc_row`](@ref)).

Do not feed this type the catalogue's `pm_h_*`, `pm_hg_*` or `dpm_*` columns, or
add `persp_*` to the row. All columns read here are free of perspective
acceleration: the model propagates the barycentre rigorously with the system's
own `rv` [m/s]. (`rv_used` of the row, in km/s, is the catalogue's best value for
it.) The columns read are the same in v0.4 and v0.5, except `gaia_c_*` of 175
stars with a literature radial velocity, by less than 0.1%.

An error is raised for a row without a calibrated position (no Gaia counterpart),
and a warning if the catalogue's `early_epoch_use` recommends another
measurement (see [`legacy_early_epoch_obs`](@ref)).

Gaia error scale. The catalogue ships it **per star**:
`gaia_k = gaia_k_mag × gaia_k_nss` (`model.json` kG × the G-bin factor
kGb<bin>, × kGn for NSS-origin rows), plus an isotropic Gaia-side floor
`gaia_c_floor` [mas²]. With `kG` omitted (the default) the row's `gaia_k_mag`
is used, times `gaia_k_nss` only if `gaia_k_nss=true`: a fit that models the
orbit from the Gaia epoch data should leave the NSS factor out (Recipe B of the
write-up), hence the default `false`. `gaia_c_floor` is added to the position
block whenever the row carries it. A scalar `kG` overrides the per-star scale. It
is required for a pre-release row without `gaia_k_mag`, since leaving the scale
out would overstate the significance of every Hipparcos offset.

# The datum

`pm_rows=false` (default): two rows, the Hipparcos position in the Gaia frame
at `t⋆ = J1991.25 + t_star` (the epoch of least position variance), as
local-plane offsets [mas] about `(ra_gaiaframe, dec_gaiaframe)`:

    y = (pmra_hip, pmdec_hip) · t_star
    Σ = hip_c + frame_var + (k² − 1) · gaia_c + gaia_c_floor · I

The *published* Hipparcos proper motion moves the position to `t⋆`: the
catalogue's position frame term was fitted to positions moved that way, so
`frame_dpm*` must not be applied here.

`pm_rows=true`: four rows, the J1991.25 solution, position and proper motion,
each with its frame term removed:

    y = (0, 0, pmra_hip − frame_dpmra, pmdec_hip − frame_dpmdec)
    Σ = hip_cov[α*, δ, μα*, μδ] + blockdiag(frame_var, frame_pm_var)
        + blockdiag((k² − 1) · gaia_c + gaia_c_floor · I, 0)

`gaia_c` is the catalogue's formal propagated Gaia covariance of the position
at `t⋆`; in the 4-row form it is applied to the J1991.25 position, which
differs by `|t_star|` ≈ 0.1 yr of propagation — a documented approximation.
The Hipparcos parallax row is not used.

# The model

    model_pos = gnomonic(barycentre at the datum epoch; about the datum origin)
                + H_pos · δa
    model_pm  = frame proper motion at J1991.25 + H_pm · δa        (pm_rows)

The barycentre comes from the system's **absolute frame**, propagated by
PlanetOrbits (`frame_position`, `frame_pmra`, `frame_pmdec`) — perspective
acceleration from the system's `rv` included, which matters: up to 388 mas
(Barnard's star) over the Hipparcos–Gaia baseline.

`δa_i` is the along-scan excursion at each IAD transit of the Hipparcos
response of `target` + `blends` relative to `ref` (the BINARYS grating model
shared with [`HipparcosIADObs`](@ref) and [`G23HObs`](@ref): the photocentre
for an unresolved source). `H = (AᵀWA)⁻¹AᵀW` is the 2007 reduction's
operator, rebuilt from the IAD with `W = diag(sres⁻²)` over the accepted
scans, and `H_pos = H_α,δ + t_star · H_μ` its position rows at `t⋆`. A
companion therefore enters exactly as it entered the catalogue solution,
not as an instantaneous offset. The BINARYS σ-inflation is not applied to
`W`: the operator is that of the published reduction.

The excursion is added to the projected barycentre in the tangent plane;
that mixes two tangent planes at the level `|H δa| · |barycentre − origin| ·
tan δ`, sub-µas for any orbit this type is meant for.

The residual is `y − model`, Gaussian with covariance `Σ`.

# Frame

**The frame is the system's**, which for a joint fit with
[`GaiaDR4AstromObs`](@ref) is Gaia DR4's. The catalogue is calibrated
against one Gaia release (it has a DR4 and a DR3 edition), and this observation takes that
release's frame to be the system's: there is no frame-offset variable. Use
the DR4 calibration of the catalogue with DR4 data; with the DR3 calibration
the DR3−DR4 frame difference is ignored.

The system must define a full absolute frame (`plx, ra, dec, pmra, pmdec,
rv, ref_epoch`), and `ref` must be the whole-system `Barycentre`. Any
`ref_epoch` is accepted.

Catalog-convention data: `reduced_lighttime_free` is `true`, as for the
other Hipparcos and Gaia types.

# Data

Give `hip_id` (default `row.hip`) and the IAD is loaded through
[`hipparcos_iad`](@ref), or pass a preloaded `iad=(; table, hip_sol)`. Use the
same IAD the catalogue used (the 2014 Java-tool files, with its shifted-record
repair: `attempt_correction=true`, the loader's default); column `repaired`
says how many records the catalogue removed.

# Variables

None by default. `fluxratio_hip` (a tuple, one entry per blend) overrides the
bodies' `flux_Hp` variables, exactly as for [`HipparcosIADObs`](@ref).
"""
struct HipparcosLegacyObs{TTable,TIAD,TTarget,TBlend,TRef,NR,TΣ} <: AbstractObs
    table::TTable          # the datum rows: quantity, value, σ (diag of Σ)
    priors::Priors
    derived::Derived
    iad::TIAD              # (; epoch, cosϕ, sinϕ) of the IAD transits
    H::Matrix{Float64}     # NR × n_transits, rows (α*, δ[, μα*, μδ])
    y::NTuple{NR,Float64}  # datum [mas, mas/yr]
    Σ::TΣ                  # NR×NR covariance
    Σinv::Matrix{Float64}
    lognorm::Float64       # −½(NR log 2π + log det Σ)
    origin::NTuple{2,Float64}            # (ra_gaiaframe, dec_gaiaframe) [deg]
    basis::NTuple{9,Float64}             # tangent basis at `origin`
    t_star::Float64                      # years from J1991.25
    epoch_datum::Float64                 # MJD of the position datum
    name::String
    target::TTarget
    blends::TBlend
    ref::TRef
    hip_id::Int
    kG::Float64
end

export HipparcosLegacyObs

likelihoodname(obs::HipparcosLegacyObs) = obs.name
refspecs(obs::HipparcosLegacyObs) = (obs.target, obs.blends..., obs.ref)
_refdesc(obs::HipparcosLegacyObs) = _blend_refdesc(obs.target, obs.blends, obs.ref)

# Solutions needed: every transit, then the position-datum epoch, then
# J1991.25 (the proper-motion rows' epoch).
epochs(obs::HipparcosLegacyObs) =
    vcat(collect(Float64, obs.iad.epoch), obs.epoch_datum, hipparcos_catalog_epoch_mjd)

# A null (Parquet `missing`) reads as NaN; `_hipleg_check` reports it.
function _hipleg_get(row, k::Symbol)
    v = getproperty(row, k)
    return ismissing(v) ? NaN : Float64(v)
end

# A row can be complete and still have no calibrated datum (no usable Gaia
# counterpart): name the columns instead of failing in a factorisation.
function _hipleg_check(what, pairs_)
    bad = [String(k) for (k, v) in pairs_ if !isfinite(v)]
    isempty(bad) || error(
        "$what: the HipTyc catalogue has no calibrated datum for this star (no value for $(join(bad, ", "))).")
    return nothing
end

"""
    hipparcos_operator(iad_table) -> Matrix (5 × n)

The Hipparcos 2007 reduction's linear operator `H = (AᵀWA)⁻¹AᵀW` (HipTyc
write-up) for one star's IAD: rows (Δα*, Δδ, ϖ, μα*, μδ) [mas, mas/yr],
columns the transits, `A = [cosϕ, sinϕ, parf, t cosϕ, t sinϕ]` with `t` in
years from J1991.25 and `W = diag(sres⁻²)`; rejected scans get zero weight.
"""
function hipparcos_operator(tab)
    n = length(tab.epoch)
    A = Matrix{Float64}(undef, n, 5)
    w = zeros(n)
    @inbounds for i in 1:n
        t = (tab.epoch[i] - hipparcos_catalog_epoch_mjd) / julian_year
        c, s = tab.cosϕ[i], tab.sinϕ[i]
        A[i, 1] = c; A[i, 2] = s; A[i, 3] = tab.parf[i]
        A[i, 4] = t * c; A[i, 5] = t * s
        w[i] = (tab.reject[i] || tab.sres[i] <= 0) ? 0.0 : inv(tab.sres[i]^2)
    end
    AtW = permutedims(A .* w)
    return (AtW * A) \ AtW
end
export hipparcos_operator

function HipparcosLegacyObs(row;
        target,
        blends=(),
        ref=Barycentre,
        kG::Union{Nothing,Real}=nothing,
        gaia_k_nss::Bool=false,
        pm_rows::Bool=false,
        hip_id=nothing,
        iad=nothing,
        catalog=nothing,
        name::AbstractString="HipLegacy",
        variables::Union{Nothing,Tuple{Priors,Derived}}=nothing,
    )
    g(k) = _hipleg_get(row, k)
    hip = isnothing(hip_id) ? Int(getproperty(row, :hip)) : Int(hip_id)
    hasproperty(row, :hip) && Int(getproperty(row, :hip)) != hip && error(
        "HipparcosLegacyObs: `hip_id=$hip` but the catalogue row is HIP $(getproperty(row, :hip)).")
    if isnothing(kG)
        hasproperty(row, :gaia_k_mag) || error(
            "HipparcosLegacyObs: the row has no per-star `gaia_k_mag` (a HipTyc pre-release before v0.3). Use HipTyc v0.4 or later, or pass `kG` = model.json's kG of that version.")
        kG = g(:gaia_k_mag) * (gaia_k_nss && hasproperty(row, :gaia_k_nss) ? g(:gaia_k_nss) : 1.0)
    end
    if hasproperty(row, :early_epoch_use)
        use = strip(string(getproperty(row, :early_epoch_use)))
        use == "hipparcos" || @warn "HipparcosLegacyObs: HipTyc does not recommend the Hipparcos solution of HIP $hip (early_epoch_use = \"$use\"); see `legacy_early_epoch_obs`."
    end
    _hipleg_check("HipparcosLegacyObs: HIP $hip",
        [k => g(k) for k in (:t_star, :ra_gaiaframe, :dec_gaiaframe, :pmra_hip, :pmdec_hip,
            :frame_var_aa, :gaia_c_aa, (pm_rows ? :hip_cov_ra_ra : :hip_c_aa))])
    kG >= 1 || @warn "HipparcosLegacyObs: kG = $kG < 1 shrinks the Hipparcos covariance; expected about 1.6-2.3."
    floor_ = hasproperty(row, :gaia_c_floor) ? g(:gaia_c_floor) : 0.0

    loaded = isnothing(iad) ? hipparcos_iad(; hip_id=hip, catalog) : iad
    tab = loaded.table
    H5 = hipparcos_operator(tab)

    t_star = g(:t_star)
    fv = [g(:frame_var_aa) g(:frame_var_ad); g(:frame_var_ad) g(:frame_var_dd)]
    gc = [g(:gaia_c_aa) g(:gaia_c_ad); g(:gaia_c_ad) g(:gaia_c_dd)]
    xs = (kG^2 - 1) .* gc .+ floor_ .* [1.0 0.0; 0.0 1.0]

    if pm_rows
        k = (:ra, :dec, :pmra, :pmdec)
        C = Matrix{Float64}(undef, 4, 4)
        for i in 1:4, j in i:4
            a, b = k[i], k[j]
            key = Symbol(:hip_cov_, a, :_, b)
            C[i, j] = C[j, i] = g(key)
        end
        pv = [g(:frame_pm_var_aa) g(:frame_pm_var_ad); g(:frame_pm_var_ad) g(:frame_pm_var_dd)]
        C[1:2, 1:2] .+= fv .+ xs
        C[3:4, 3:4] .+= pv
        y = (0.0, 0.0, g(:pmra_hip) - g(:frame_dpmra), g(:pmdec_hip) - g(:frame_dpmdec))
        H = H5[[1, 2, 4, 5], :]
        qty = [:ra, :dec, :pmra, :pmdec]
    else
        C = [g(:hip_c_aa) g(:hip_c_ad); g(:hip_c_ad) g(:hip_c_dd)] .+ fv .+ xs
        # The published proper motion, without frame_dpm*: `frame_dra/ddec` were
        # fitted to positions moved to t_star with it (catalogue step 05).
        y = (g(:pmra_hip) * t_star, g(:pmdec_hip) * t_star)
        H = vcat(H5[1:1, :] .+ t_star .* H5[4:4, :], H5[2:2, :] .+ t_star .* H5[5:5, :])
        qty = [:ra, :dec]
    end
    C = Symmetric(C)
    F = cholesky(C)   # throws on a non-positive-definite block
    NR = length(y)
    lognorm = -0.5 * (NR * log(2π) + logdet(F))
    Σinv = Matrix(inv(F))

    origin = (g(:ra_gaiaframe), g(:dec_gaiaframe))
    basis = _dr4_tangent_basis(origin...)
    epoch_datum = hipparcos_catalog_epoch_mjd + t_star * julian_year
    datum_epochs = pm_rows ? fill(hipparcos_catalog_epoch_mjd, NR) : fill(epoch_datum, NR)
    table = Table(; quantity=qty, value=collect(y), σ=sqrt.(diag(C)), epoch=datum_epochs)
    iadtab = Table(; epoch=collect(Float64, tab.epoch), cosϕ=collect(Float64, tab.cosϕ),
        sinϕ=collect(Float64, tab.sinϕ))

    if isnothing(variables)
        variables = (Priors(), Derived())
    end
    (priors, derived) = variables

    targetspec = refspec(target)
    blendspecs = map(refspec, Tuple(blends))
    refspec_ = refspec(ref)
    return HipparcosLegacyObs{typeof(table),typeof(iadtab),typeof(targetspec),
        typeof(blendspecs),typeof(refspec_),NR,typeof(C)}(
        table, priors, derived, iadtab, H, y, C, Σinv, lognorm, origin, basis,
        t_star, epoch_datum, String(name), targetspec, blendspecs, refspec_, hip, Float64(kG))
end

function check_siblings(obs::HipparcosLegacyObs, @nospecialize(all_obs), ctx)
    :ra in ctx.framevars || error("""
        System $(ctx.name): HipparcosLegacyObs "$(obs.name)" needs an absolute frame \
        (`plx, ra, dec, pmra, pmdec, rv, ref_epoch` in the system block): its datum is \
        an absolute Hipparcos position in the Gaia frame, compared with the system \
        barycentre propagated to 1991.""")
    obs.ref isa BarycentreSpec{()} || error("""
        System $(ctx.name): HipparcosLegacyObs "$(obs.name)" has `ref=$(obs.ref)`; the \
        absolute frame describes the whole-system barycentre, so use `ref=Barycentre`.""")
    return nothing
end

@inline _hipleg_pos(sol::PlanetOrbits._AbsSol) = frame_position(sol)
@noinline _hipleg_pos(@nospecialize sol) = error(
    "HipparcosLegacyObs needs a system with a full absolute frame " *
    "(`plx, ra, dec, pmra, pmdec, rv, ref_epoch`).")

"""
    _hipleg_model(obs, ctx, T) -> NTuple{NR}

The modelled datum: the propagated barycentre (and its proper motion) plus
the operator applied to the along-scan Hipparcos response.
"""
function _hipleg_model(obs::HipparcosLegacyObs{<:Any,<:Any,<:Any,<:Any,<:Any,NR},
                       ctx::ObsContext, ::Type{T}) where {NR,T}
    sys = ctx.system
    n = length(obs.iad.epoch)
    targetref = ref(ctx, obs.target)
    reference = ref(ctx, obs.ref)
    blends = resolverefs(ctx, obs.blends)
    bidx = map(c -> c.idx, blends)
    masses = sys.masses
    active = map(c -> !iszero(PlanetOrbits._primal(masses[c.idx])), blends)
    f_hip = _g23h_fluxratios(ctx.θ_obs, :fluxratio_hip, Val(:Hp), sys,
        targetref.idx, bidx, active, T)

    Hδa = ntuple(_ -> zero(T), Val(NR))
    if !(_g23h_static_source(reference, targetref) && !any(active))
        @no_escape ctx.buf begin
            Δα = @alloc(T, n); fill!(Δα, zero(T))
            Δδ = @alloc(T, n); fill!(Δδ, zero(T))
            σi = @alloc(T, n); fill!(σi, one(T))
            _hippacentre!(Δα, Δδ, σi, ctx, 1:n, obs.iad.cosϕ, obs.iad.sinϕ,
                targetref, reference, blends, f_hip, active, HIPPARCOS_GRID_STEP_ARCSEC, T)
            H = obs.H
            Hδa = ntuple(Val(NR)) do r
                acc = zero(T)
                @inbounds for i in 1:n
                    acc += H[r, i] * (Δα[i] * obs.iad.cosϕ[i] + Δδ[i] * obs.iad.sinϕ[i])
                end
                acc
            end
        end
    end

    if NR == 2
        sol = solutionat(ctx, n + 1)
        ξ, η = _dr4_project(_hipleg_pos(sol), zero(T), zero(T), obs.basis)
        return (ξ + Hδa[1], η + Hδa[2])
    else
        sol = solutionat(ctx, n + 2)
        ξ, η = _dr4_project(_hipleg_pos(sol), zero(T), zero(T), obs.basis)
        return (ξ + Hδa[1], η + Hδa[2],
                frame_pmra(sol) + Hδa[3], frame_pmdec(sol) + Hδa[4])
    end
end

"""
    simulate(obs::HipparcosLegacyObs, ctx) -> NamedTuple

`model` (the modelled datum), `resid` (`y − model`) and `chi2`.
"""
function simulate(obs::HipparcosLegacyObs, ctx::ObsContext)
    T = _system_number_type(ctx.θ_system)
    m = _hipleg_model(obs, ctx, T)
    r = collect(obs.y) .- collect(m)
    return (; model=collect(m), resid=r, chi2=dot(r, obs.Σinv * r))
end

function ln_like(obs::HipparcosLegacyObs{<:Any,<:Any,<:Any,<:Any,<:Any,NR},
                 ctx::ObsContext) where {NR}
    T = _system_number_type(ctx.θ_system)
    m = _hipleg_model(obs, ctx, T)
    r = ntuple(i -> obs.y[i] - m[i], Val(NR))
    q = zero(T)
    @inbounds for i in 1:NR, j in 1:NR
        q += r[i] * obs.Σinv[i, j] * r[j]
    end
    ll = T(obs.lognorm) - q / 2
    return isnan(ll) ? convert(T, -Inf) : ll
end

function generate_from_params(obs::HipparcosLegacyObs{TT,TI,TA,TB,TR,NR,TΣ},
                              ctx::ObsContext; add_noise) where {TT,TI,TA,TB,TR,NR,TΣ}
    m = Float64.(collect(simulate(obs, ctx).model))
    if add_noise
        m .+= cholesky(obs.Σ).L * randn(NR)
    end
    y = ntuple(i -> m[i], Val(NR))
    table = Table(obs.table; value=collect(y))
    return HipparcosLegacyObs{typeof(table),TI,TA,TB,TR,NR,TΣ}(
        table, obs.priors, obs.derived, obs.iad, obs.H, y, obs.Σ, obs.Σinv,
        obs.lognorm, obs.origin, obs.basis, obs.t_star, obs.epoch_datum, obs.name,
        obs.target, obs.blends, obs.ref, obs.hip_id, obs.kG)
end

# Hipparcos 2007 is catalog-convention data (light-time-free standard model,
# ESA 1997 Vol. 1 Sect. 1.5.5); the HipTyc calibration propagated Gaia the same
# way. See `reduced_lighttime_free` in model/corrections.jl.
reduced_lighttime_free(::Type{<:HipparcosLegacyObs}) = true
