# ---------------------------------------------------
# O'Neil et al. 2019 observable-based priors
#
#   ObsPriorONeil2019(obs; orbit, …)   wraps ONE observation: obs's likelihood
#                                      + the O'Neil term over obs's epochs.
#   ONeil2019Prior(obs₁, obs₂, …; orbit, …)
#                                      a prior-shaped term: the O'Neil term over
#                                      the UNION of several observations' epochs
#                                      (the paper's single sum), data not included.
#
# Both reduce an observation to a flat per-epoch table — epoch, weight, which
# orbital observable it constrains, and how that observable maps to what was
# measured — through one `_oneil_epochs` method per observation type. The term
# itself is then the same for every data type.
#
# Included after every likelihood it knows how to read (it dispatches on them).
# ---------------------------------------------------

const _ONEIL_AU_PER_YR_IN_M_PER_S = 4740.470463533348

"""
    _ONeilEpochs

Flattened design of one or more observations for the O'Neil term:

  - `t`        epoch [MJD]
  - `w`        weight `1 / Πσ` in the measured units (mas⁻², (au/yr)⁻², (mas/yr)⁻²)
  - `vel`      `false`: the epoch constrains the orbital *position* (X, Y) → J_astro;
               `true`: the orbital *velocity* (V_X, V_Y) → J_RV
  - `angular`  the measurement is angular (mas or mas/yr), so the orbital-to-measured
               volume conversion carries ϖ²
  - `reflex`   the measurement follows the *host's reflex*, κ × (relative orbit), so
               the conversion carries κ² (see `kappa=` in [`ObsPriorONeil2019`](@ref))
"""
struct _ONeilEpochs
    t::Vector{Float64}
    w::Vector{Float64}
    vel::Vector{Bool}
    angular::Vector{Bool}
    reflex::Vector{Bool}
end
_ONeilEpochs() = _ONeilEpochs(Float64[], Float64[], Bool[], Bool[], Bool[])
Base.length(d::_ONeilEpochs) = length(d.t)
Base.vcat(ds::_ONeilEpochs...) = _ONeilEpochs((vcat((getfield(d, f) for d in ds)...)
                                               for f in fieldnames(_ONeilEpochs))...)
_oneil_needs_plx(d::_ONeilEpochs) = any(d.angular)

_oneil_block(t, w; vel, angular, reflex) =
    _ONeilEpochs(collect(Float64, t), collect(Float64, w), fill(vel, length(t)),
                 fill(angular, length(t)), fill(reflex, length(t)))

_oneil_det2(a, b, d) = sqrt(a * d - b^2)

# ---------------- one method per observation type ----------------

"""
    _oneil_epochs(obs, orbitspecs) -> _ONeilEpochs

The O'Neil design of one observation. Add a method to support a new type.
"""
_oneil_epochs(obs::AbstractObs, _) = error(
    "O'Neil 2019 prior: no `_oneil_epochs` method for $(typeof(obs).name.name). " *
    "Supported: RelAstromObs, RadialVelocityObs, GaiaDR4AstromObs, " *
    "HipparcosLegacyObs, TychoLegacyObs, FGSEpochAstromObs.")

# Relative astrometry: the companion's position about its host — the relative
# orbit itself, no κ. Weight 1/(σ_ra σ_dec), or 1/(σ_sep · sep σ_pa) for sep/PA.
function _oneil_epochs(obs::RelAstromObs, _)
    t = obs.table
    w = hasproperty(t, :σ_ra) ? @.(1 / (t.σ_ra * t.σ_dec)) :
        @.(1 / (t.σ_sep * t.sep * t.σ_pa))
    return _oneil_block(t.epoch, w; vel=false, angular=true, reflex=false)
end

# Radial velocities: 1-D v_z, so the paper's volume is σ_v² (its eq. for case b).
# A stellar RV (target ≠ any of the orbits named) is reflex (κ); an RV of a
# named companion itself is treated as relative (factor 1).
function _oneil_epochs(obs::RadialVelocityObs, orbitspecs)
    t = obs.table
    w = @. (_ONEIL_AU_PER_YR_IN_M_PER_S / t.σ_rv)^2
    reflex = !(obs.target in orbitspecs)
    return _oneil_block(t.epoch, w; vel=true, angular=false, reflex)
end

# Gaia DR4: one along-scan coordinate per row. As for the 1-D v_z, the 2-D
# orbital Jacobian is kept and the volume is σ_al². Reflex (dark companions:
# the photocentre is the host).
_oneil_epochs(obs::GaiaDR4AstromObs, _) =
    _oneil_block(obs.table.epoch, 1 ./ obs.table.centroid_pos_error_al .^ 2;
                 vel=false, angular=true, reflex=true)

# Hipparcos Legacy: a catalogue datum, not epochs. The position rows are one
# position epoch (at `epoch_datum`, or at J1991.25 when proper-motion rows are
# used); the proper-motion rows, when present, are one *velocity* epoch at
# J1991.25 (an instantaneous-pm approximation to the ~3 yr mean motion).
function _oneil_epochs(obs::HipparcosLegacyObs, _)
    Σ = obs.Σ
    NR = length(obs.y)
    tpos = NR == 4 ? hipparcos_catalog_epoch_mjd : obs.epoch_datum
    d = _oneil_block([tpos], [1 / _oneil_det2(Σ[1, 1], Σ[1, 2], Σ[2, 2])];
                     vel=false, angular=true, reflex=true)
    if NR == 4
        d = vcat(d, _oneil_block([hipparcos_catalog_epoch_mjd],
                                 [1 / _oneil_det2(Σ[3, 3], Σ[3, 4], Σ[4, 4])];
                                 vel=true, angular=true, reflex=true))
    end
    return d
end

# Tycho Legacy: one position datum at the published (mean) epoch; the
# covariance is evaluated at the Gaia parallax (its ϖ dependence is a
# second-order effect on a prior weight).
function _oneil_epochs(obs::TychoLegacyObs, _)
    a, b, d = _tycleg_cov(obs, obs.plx_gaia)
    tpos = _tycleg_jyear2mjd((obs.epoch_ra + obs.epoch_dec) / 2)
    return _oneil_block([tpos], [1 / _oneil_det2(a, b, d)]; vel=false, angular=true, reflex=true)
end

# HST FGS normal points: 2-D (x, y) per epoch, 1/(σ_x σ_y) (marginal σ).
_oneil_epochs(obs::FGSEpochAstromObs, _) =
    _oneil_block(obs.table.epoch, @.(1 / (obs.table.σ_x * obs.table.σ_y));
                 vel=false, angular=true, reflex=true)

# ---------------- the Jacobians ----------------

"""
    _oneil_J_astro(e, P, m, E)
    _oneil_J_rv(e, P, m, E)

O'Neil et al. 2019 eqs. for ∂(X,Y)/∂(e,P) (eq. 36a in the published numbering)
and ∂(V_X,V_Y)/∂(e,P), **divided by the common factor (GM)^{2/3}** (au, yr,
M⊙, G = 4π²), with `P` in years, `m = 2π(t − tp)/P` the UNWRAPPED mean anomaly
and `E` the eccentric anomaly (only sin E, cos E enter, so E may be wrapped).
"""
@inline _oneil_J_astro(e, P, m, E) =
    -(cbrt(P / (2π^4)) / 6) *
    (2 * (e^2 - 2) * sin(E) + e * (3m + sin(2E)) + 3m * cos(E)) / sqrt(1 - e^2)
@inline _oneil_J_rv(e, P, m, E) =
    (cbrt(π^2 / 2) / (3 * P^(5 / 3))) *
    (sin(E) * (e^2 * cos(2E) + 3e^2 - 2) + cos(E) * (6m - 2e * sin(E))) /
    (sqrt(1 - e^2) * (1 - e * cos(E))^3)

# ---------------- the term ----------------

# Companion fraction κ = m_p / M_row of the orbit `spec` places.
@inline function _oneil_kappa(ctx, spec::BodyRefSpec{N}, row) where {N}
    return getproperty(ctx.θ_system.bodies, N).mass / row.M
end

"""
    _oneil_logprior(D, ctx, orbitspecs, kappa, tau_jacobian)

Σ over the named orbits of

    log( Σ_j s_j w_j |J_j(e, P, m_j)| ) [+ log P_days if tau_jacobian]

with `s_j = ϖ²` for angular rows (× κ² for reflex rows when `kappa=:keep`).
"""
function _oneil_logprior(D::_ONeilEpochs, ctx::ObsContext, orbitspecs, kappa::Symbol, tau_jacobian::Bool)
    T = _system_number_type(ctx.θ_system)
    lp = zero(T)
    length(D) == 0 && return lp
    ϖ² = _oneil_needs_plx(D) ? ctx.θ_system.plx^2 : one(T)
    posys = ctx.system
    ks = _selected_rows(ctx, orbitspecs)
    for (k, spec) in zip(ks, orbitspecs)
        row = @inbounds posys.rows[k]
        e = row.e
        P = 2π / row.n                          # Julian years
        κ² = kappa === :keep ? _oneil_kappa(ctx, spec, row)^2 : one(T)
        S = zero(T)
        for j in eachindex(D.t)
            # Unwrapped mean anomaly relative to the row's own tp (paper: ∂/∂P at fixed T_o).
            m = row.n * (D.t[j] - row.tp) / PlanetOrbits.year2day_julian
            E = PlanetOrbits.kepler_solver(m, e)
            J = D.vel[j] ? _oneil_J_rv(e, P, m, E) : _oneil_J_astro(e, P, m, E)
            s = D.w[j] * abs(J)
            D.angular[j] && (s *= ϖ²)
            D.reflex[j] && (s *= κ²)
            S += s
        end
        lp += log(S)
        tau_jacobian && (lp += log(P * PlanetOrbits.year2day_julian))
    end
    return lp
end

function _oneil_check_kappa(kappa)
    kappa in (:drop, :keep) || error("ObsPriorONeil2019: `kappa` must be :drop or :keep, got $(repr(kappa))")
    return kappa
end

const _ONEIL_DOC_COMMON = """
# Priors you must set yourself

The correction is only the paper's prior if the model's own priors are
  - `Uniform` on the period `P` (not on `a`, not `LogUniform`),
  - `Uniform` on `e`,
  - `Sine()` on `i` (the paper's P(i) ∝ sin i), `Uniform` on `ω` and `Ω`,
  - uniform in the time of periastron `tp` (see `tau_jacobian`).
Nothing here enforces that. The range of the `P` prior has a large effect on
the fit and the paper gives no recommendation.

# What the term is (O'Neil et al. 2019, AJ 158, 4, §2.2)

Only (P, e) are transformed. Per named orbit, with the sum over every epoch
`j` of every observation the term covers:

    log-prior += log( Σ_j s_j w_j |J_j| )        [+ log P if `tau_jacobian`]

  - `J_j` is ∂(X,Y)/∂(e,P) (positions; eq. 36a) or ∂(V_X,V_Y)/∂(e,P) (velocities:
    RVs, Hipparcos proper motions) of the *relative* orbit at epoch `t_j`, with
    the mean anomaly **unwrapped**, m = n (t_j − tp). The common factor
    (GM)^{2/3} is dropped (the paper conditions on the mass).
  - `w_j = 1/Πσ` in the measured units: 1/(σ_ra σ_dec) for 2-D astrometry,
    1/σ_al² for Gaia along-scan rows, 1/σ_v² for RVs (σ_v in au/yr), 1/√det Σ
    for catalogue data. 1-D measurements use σ² as the paper does for v_z.
    Measurement σ only: fitted jitters are not included.
  - `s_j = ϖ²` for angular data (the paper's 1/R_o²), which is what makes
    astrometric and RV terms commensurable; × κ² for host-reflex data when
    `kappa=:keep`.

**tp branch.** `tp` is only defined modulo P, and J depends on which periastron
passage is called `tp` (shifting it by P changes every m by 2π). The term uses
the hierarchy row's `tp` exactly as the model produced it. With the usual
`tp = τ P + epoch_ref`, τ ∈ [0, 1), that is the passage just after
`epoch_ref`; choose `epoch_ref` near the middle of the data.

**Reflex and κ** (`kappa=`). Host-reflex data (stellar RVs, Gaia, Hipparcos,
Tycho, FGS) measure κ × the relative orbit, κ = m_p/(M + m_p), so the
orbital-to-measured volume picks up κ².
  - `:drop` (default): κ² is left out. When every term covered is reflex (or every
    term relative) κ² is a common factor that does not depend on (P, e); kept,
    it would act as a ∝ m_p² prior on the companion mass, which the paper never
    intends (it transforms (P, e) only). Mixing *relative* astrometry with
    *reflex* data in one term under `:drop` mis-weights them by κ².
  - `:keep`: κ² is applied to reflex rows (κ = companion mass / the row's total
    mass). Use it when combining relative and reflex data, and set the mass
    prior knowing it is multiplied by κ².

**`tau_jacobian`** (default `false`). The paper puts a uniform prior on T_o.
If the model samples τ ~ U(0, 1) with tp = τP + ref, the implied prior on tp
is 1/P;
`tau_jacobian=true` adds log P to restore uniform T_o. Leave it `false` if `tp`
itself is sampled uniformly.
"""

"""
    ObsPriorONeil2019(obs; orbit=nothing, kappa=:drop, tau_jacobian=false)

The observable-based prior of K. O'Neil et al. 2019, *"Improving Orbit
Estimates for Incomplete Orbits with a New Approach to Priors"*, applied on top
of ONE observation: this object evaluates `obs`'s log-likelihood and adds the
O'Neil term over `obs`'s epochs. List **only the wrapper** in `observations=`.

Supported observations (one method each): `RelAstromObs`, `RadialVelocityObs`
(uses the RV Jacobian), `GaiaDR4AstromObs` (1-D along-scan weights),
`HipparcosLegacyObs` and `TychoLegacyObs` (catalogue-epoch position — and,
for Hipparcos with proper-motion rows, velocity — terms), `FGSEpochAstromObs`.

# Several observations: use `ONeil2019Prior`

The paper's prior is the log of ONE sum over all epochs of all data types.
Wrapping two observations separately adds two logs, i.e. a *product* of
per-observation sums, which is a different prior (and grows with the number
of wrappers). To combine data types, list the observations themselves and add
a single [`ONeil2019Prior`](@ref)`(obs₁, obs₂, …; orbit=…)`. For a single
observation the two are identical.

# The orbit

  - `orbit=nothing` (default) takes `obs.target` — right for relative astrometry.
  - `orbit=b` names it; **reflex data (stellar RVs, Gaia, Hipparcos, Tycho, FGS)
    need this**, since their target is the host.
  - `orbit=(b, c)` adds one term per orbit.

$_ONEIL_DOC_COMMON
"""
struct ObsPriorONeil2019{TL<:AbstractObs,TTable,TO<:Tuple} <: AbstractObs
    wrapped_like::TL
    table::TTable
    priors::Priors
    derived::Derived
    orbit::TO
    design::_ONeilEpochs
    kappa::Symbol
    tau_jacobian::Bool
end

function ObsPriorONeil2019(wrapped::AbstractObs; orbit=nothing, kappa::Symbol=:drop,
                           tau_jacobian::Bool=false)
    specs = _oneil_orbitspecs(wrapped, orbit)
    D = _oneil_epochs(wrapped, specs)
    tab = hasproperty(wrapped, :table) ? wrapped.table : nothing
    return ObsPriorONeil2019{typeof(wrapped),typeof(tab),typeof(specs)}(
        wrapped, tab, wrapped.priors, wrapped.derived, specs, D,
        _oneil_check_kappa(kappa), tau_jacobian)
end

"""
    ONeil2019Prior(obs₁, obs₂, …; orbit, kappa=:drop, tau_jacobian=false, name="ONeil2019")

The O'Neil et al. 2019 prior over the **union** of several observations'
epochs — the paper's single sum — as a prior-shaped term. It reads only the
observations' epochs and uncertainties, never their values: list the
observations themselves in `observations=` as well (unwrapped).

    System(…, observations=[rvs..., dr4, hip, ONeil2019Prior(rvs..., dr4, hip; orbit=(b, c))], …)

Use ONE `ONeil2019Prior` per orbit set. `orbit` is required (there is no single
target to inherit). `_isprior` is `true`: it is not held out by cross-validation.

$_ONEIL_DOC_COMMON
"""
struct ONeil2019Prior{TO<:Tuple} <: AbstractObs
    priors::Priors
    derived::Derived
    orbit::TO
    design::_ONeilEpochs
    kappa::Symbol
    tau_jacobian::Bool
    name::String
end

function ONeil2019Prior(obs::AbstractObs...; orbit, kappa::Symbol=:drop,
                        tau_jacobian::Bool=false, name::AbstractString="ONeil2019")
    isempty(obs) && error("ONeil2019Prior needs at least one observation")
    specs = _oneil_orbitspecs(first(obs), orbit)
    D = vcat((_oneil_epochs(o, specs) for o in obs)...)
    if kappa === :drop && length(unique(D.reflex)) > 1
        @warn "ONeil2019Prior mixes relative and host-reflex data with kappa=:drop: " *
              "the two are mis-weighted by κ². Consider kappa=:keep."
    end
    return ONeil2019Prior(Priors(), Derived(), specs, D, _oneil_check_kappa(kappa),
                          tau_jacobian, String(name))
end

export ObsPriorONeil2019, ONeil2019Prior

# Default: the wrapped observation's own target. It is a real default rather
# than a guess for the astrometric case — "the orbit of the body whose position
# this measures" — but it is wrong for reflex data, whose target is the host, so
# an unplaceable default is reported at model-build time (through `refspecs`).
function _oneil_orbitspecs(wrapped::AbstractObs, orbit)
    specs = if orbit === nothing
        hasproperty(wrapped, :target) || error(
            "ObsPriorONeil2019 could not infer which orbit it applies to: " *
            "$(typeof(wrapped).name.name) has no `target`. Pass `orbit=b`.")
        (refspec(wrapped.target),)
    elseif orbit isa Tuple || orbit isa AbstractVector
        map(refspec, Tuple(orbit))
    else
        (refspec(orbit),)
    end
    if !all(s -> s isa BodyRefSpec, specs)
        got = join(map(_refstr, specs), ", ")
        error(
            "ObsPriorONeil2019's `orbit=` names the body (or bodies) whose orbits " *
            "the Jacobian is computed for, so each entry must be a `Body` model " *
            "node or a `Symbol` naming one; got $got. A `Barycentre`/`Photocentre` " *
            "has no orbit of its own — name the companion instead, e.g. " *
            "`ObsPriorONeil2019(rvs; orbit=b)`.")
    end
    return specs
end

# ---------------- wrapper interface ----------------

likelihoodname(obs::ObsPriorONeil2019) = "obspri_" * likelihoodname(obs.wrapped_like)

# It wraps data, and it only reaches the log density through calculations
# involving those data points, so it is *not* one of the prior-shaped terms —
# it counts as a likelihood and participates in cross-validation.
_isprior(::ObsPriorONeil2019) = false

epochs(obs::ObsPriorONeil2019) = epochs(obs.wrapped_like)
refspecs(obs::ObsPriorONeil2019) = (refspecs(obs.wrapped_like)..., obs.orbit...)
_refdesc(obs::ObsPriorONeil2019) = _refdesc(obs.wrapped_like) *
                                   "  [O'Neil Jacobian over " *
                                   join(map(_refstr, obs.orbit), ", ") * "]"

_oneil_rewrap(obs::ObsPriorONeil2019, inner) =
    ObsPriorONeil2019(inner; orbit=obs.orbit, kappa=obs.kappa, tau_jacobian=obs.tau_jacobian)

likeobj_from_epoch_subset(obs::ObsPriorONeil2019, inds) =
    _oneil_rewrap(obs, likeobj_from_epoch_subset(obs.wrapped_like, inds))

simulate(obs::ObsPriorONeil2019, ctx::ObsContext) = simulate(obs.wrapped_like, ctx)

# The *wrapper* has to survive data generation, so a chain fit to simulated
# data lines up column-for-column with the original (PPC, SBC, completeness).
generate_from_params(obs::ObsPriorONeil2019, ctx::ObsContext; add_noise) =
    _oneil_rewrap(obs, generate_from_params(obs.wrapped_like, ctx; add_noise))

ln_like(obs::ObsPriorONeil2019, ctx::ObsContext) =
    ln_like(obs.wrapped_like, ctx) +
    _oneil_logprior(obs.design, ctx, obs.orbit, obs.kappa, obs.tau_jacobian)

has_correction_impact(::Type{<:ObsPriorONeil2019{TL}}) where {TL} =
    has_correction_impact(TL)
reduced_lighttime_free(::Type{<:ObsPriorONeil2019{TL}}) where {TL} =
    reduced_lighttime_free(TL)
correction_impact(obs::ObsPriorONeil2019, a::ObsContext, b::ObsContext) =
    correction_impact(obs.wrapped_like, a, b)
correction_advisories(obs::ObsPriorONeil2019, ctx::ObsContext) =
    correction_advisories(obs.wrapped_like, ctx)

# ---------------- combined-term interface ----------------

likelihoodname(obs::ONeil2019Prior) = obs.name
_isprior(::ONeil2019Prior) = true
epochs(::ONeil2019Prior) = Float64[]          # anomalies come from the row elements
refspecs(obs::ONeil2019Prior) = obs.orbit
_refdesc(obs::ONeil2019Prior) = "O'Neil 2019 prior over $(length(obs.design)) epochs  [" *
                                join(map(_refstr, obs.orbit), ", ") * "]"
likeobj_from_epoch_subset(obs::ONeil2019Prior, _) = obs
TypedTables.Table(::ONeil2019Prior) = nothing
ln_like(obs::ONeil2019Prior, ctx::ObsContext) =
    _oneil_logprior(obs.design, ctx, obs.orbit, obs.kappa, obs.tau_jacobian)
