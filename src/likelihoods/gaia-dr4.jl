# ---------------------------------------------------
# Gaia DR4 epoch astrometry (along-scan)
#
# The v1 version carried three things that no longer exist here:
#   - a hand-summed loop over companions with `raoff(sol, mass)` scaling,
#     which only worked because every companion orbited the same star;
#   - a branch on the orbit *type* (`OrbitSolutionAbsoluteVisual`) to pick
#     between two barycentre-position models;
#   - a `fluxratio` vector indexed positionally by companion.
#
# All three are now one line: the photocentre's offset from whatever
# reference the observation declares. Blended photocentres of several
# luminous bodies are correct by construction, because the weights are
# recomputed from the bodies' fluxes every sample.
#
# The reference point — where the excursion is measured from — has two
# sources, chosen by the system's frame:
#
#   - parallax-only (`plx` alone): a straight line in the local plane built
#     from this observation's own `ra_offset_mas`/`dec_offset_mas`/`pmra`/
#     `pmdec`/`ref_epoch` variables, and the constant `plx`. Unchanged since
#     the v2 port, bit for bit.
#   - absolute frame (`plx, ra, dec, pmra, pmdec, rv, ref_epoch`): the
#     barycentre's *propagated* direction from PlanetOrbits (`frame_ra`/
#     `frame_dec`), projected gnomonically about the tangent point the data
#     are counted from (`ra0`, `dec0`), with the parallax at the epoch. Before
#     this, the frame's propagation — perspective acceleration, the
#     epoch-dependent parallax, the light-time terms — never reached the DR4
#     likelihood: the reference point was the straight line even when the
#     system carried the full frame.
#
# Under the absolute frame the excursion (gnomonic about the barycentre's
# direction, as PlanetOrbits reports it) is not *added* to the projected
# barycentre: the two are coordinates in different tangent planes, and the
# sum is wrong by ~ |excursion| · |offset from the tangent point| · tan δ —
# mas for an arcsecond-scale photocentre–barycentre separation. The source's
# direction is rebuilt on the sphere and projected about the tangent point
# instead (`_dr4_project`), and its parallax is its own (`_dr4_source_plx`).
# ---------------------------------------------------

# The sub-pixel sinusoid's part of the likelihood, from the columns
# `reduce_dr4_transits` adds. `design[c]` is the change of every abscissa per
# unit change of coefficient `c`, `ref` the coefficients already removed from
# the abscissae, and `score`/`info` the within-transit log-likelihood about
# them, summed over the kept transits: `score ⋅ d - d' info d / 2` at `ref + d`.
struct _DR4SubpixelTerms
    design::NTuple{4,Vector{Float64}}
    ref::SVector{4,Float64}
    score::SVector{4,Float64}
    info::SMatrix{4,4,Float64,16}
end
_DR4SubpixelTerms() = _DR4SubpixelTerms(ntuple(_ -> Float64[], 4),
    zero(SVector{4,Float64}), zero(SVector{4,Float64}), zero(SMatrix{4,4,Float64,16}))

function _DR4SubpixelTerms(table, fov, w)
    on(f, col) = Float64[fov[i] == f ? col[i] : 0.0 for i in eachindex(fov)]
    function refcoef(f, col)
        v = unique(col[i] for i in eachindex(fov) if fov[i] == f)
        length(v) <= 1 || error("GaiaDR4AstromObs: the table's sub-pixel reference " *
            "coefficients vary within a field of view, so it joins separate reductions. " *
            "Reduce all of a source's CCD observations together.")
        return isempty(v) ? 0.0 : Float64(v[1])
    end
    tot(f, col) = sum(w[i] * col[i] for i in eachindex(fov) if fov[i] == f; init=0.0)
    t = table
    score(f) = (tot(f, t.subpixel_score_sin), tot(f, t.subpixel_score_cos))
    ss1, sc1, cc1 = tot(1, t.subpixel_info_ss), tot(1, t.subpixel_info_sc), tot(1, t.subpixel_info_cc)
    ss2, sc2, cc2 = tot(2, t.subpixel_info_ss), tot(2, t.subpixel_info_sc), tot(2, t.subpixel_info_cc)
    return _DR4SubpixelTerms(
        (on(1, t.subpixel_sin), on(1, t.subpixel_cos), on(2, t.subpixel_sin), on(2, t.subpixel_cos)),
        SVector(refcoef(1, t.subpixel_sin_ref), refcoef(1, t.subpixel_cos_ref),
            refcoef(2, t.subpixel_sin_ref), refcoef(2, t.subpixel_cos_ref)),
        SVector(score(1)..., score(2)...),
        @SMatrix [ss1 sc1 0.0 0.0; sc1 cc1 0.0 0.0; 0.0 0.0 ss2 sc2; 0.0 0.0 sc2 cc2])
end

"""
    GaiaDR4AstromObs(data; target=Photocentre, ref=Barycentre, name="GaiaDR4",
                     detrend=false, tangent_point=nothing,
                     fov_offsets=true, subpixel=true, G=nothing, bp_rp=nothing,
                     variables=nothing)

Gaia DR4 individual (epoch) astrometry: one along-scan abscissa per
transit.

Make `data` from the archive's per-CCD table with
[`reduce_dr4_transits`](@ref), which also supplies what the two bright-star
calibration terms below need:

```julia
GaiaDR4AstromObs(reduce_dr4_transits(ccd); bp_rp=0.8)
```

In general `data` needs `:epoch` [MJD], `:scan_pos_angle` ψ [**degrees**],
`:parallax_factor_al` [dimensionless], `:centroid_pos_al` [mas] and
`:centroid_pos_error_al` [mas]; an `:outlier_flag` column is honoured if
present. The DR4 epoch-astrometry table's `:ra0`/`:dec0` columns [deg] —
the tangent point the local-plane coordinates are counted from — are read
if present, and are **required** when the system has an absolute frame (see
"Reference point" below); `tangent_point=(ra0, dec0)` [deg] supplies them
for a table that lacks the columns.

# Units
`scan_pos_angle` is the only angle-like column, and it is taken in
**degrees** — the unit the Gaia archive publishes it in (the DR4 VOTABLE
declares `unit="deg"`), so a table read straight out of the archive needs no
conversion. The conversion to radians happens once here, at construction:
`obs.table` keeps the data verbatim in degrees, while the `sinψ`/`cosψ` the
likelihood projects with are radian-based derived quantities. Everything
else is unchanged: epochs in MJD, along-scan positions and uncertainties in
mas, parallax factors dimensionless.

The model for each transit is

    w = Δα* sin ψ + Δδ cos ψ + ϖ · f_al

where `Δα*, Δδ` are the local-plane coordinates of the reference point (see
below) plus the offset of `target` from `ref` — normally the photocentre
relative to the system barycentre.

# Reference point: parallax-only vs absolute frame

Which reference-point model applies is decided by the frame the **system**
block defines, never by a keyword here.

**Parallax-only system** (`plx` alone). The reference point moves in a
straight line in the local plane, from this observation's own variables:

    Δα* = ra_offset_mas + pmra · (t − ref_epoch)
    Δδ  = dec_offset_mas + pmdec · (t − ref_epoch)
    ϖ   = plx                                      # constant

so `ra_offset_mas`/`dec_offset_mas` absorb the offset between the data's
tangent point and the barycentre, and no tangent point is needed.

**Absolute frame** (`plx, ra, dec, pmra, pmdec, rv, ref_epoch` in the system
block). The system block owns the barycentre's position and motion, and
PlanetOrbits propagates it rigorously in 3D. At each transit the modelled
point is the `target`'s apparent direction — the barycentre's propagated
direction `(frame_ra(sol), frame_dec(sol))` displaced on the sphere by the
target's excursion from it — projected **gnomonically** about the tangent
point `(ra0, dec0)` that DR4's `centroid_pos_al` is counted from. The
parallax term uses the target's own parallax *at that epoch*,
`1000 / (d(t) + Δz)` [mas] for the barycentre's propagated distance `d(t)`
and the target's line-of-sight offset `Δz` from it:

    (Δα*, Δδ) = gnomonic(direction of target; about = (ra0, dec0))   [mas]
    ϖ         = ϖ_target(t)

So perspective acceleration (≈ 5 mas over DR4 for Barnard's star), the
change of parallax with distance (≈ 0.18 mas across the DR4 window for
Barnard's star, ±0.09 mas about the reference epoch), and — when
`barycentric_lighttime` is on — the light-time terms all reach the
abscissae. The system's `plx` is the barycentre's parallax at the frame's
`ref_epoch`.

**The absolute frame is Gaia DR4's.** The system's `ra`, `dec`, `pmra`,
`pmdec` are the barycentre's position and proper motion *in the DR4 frame*
at `ref_epoch`, so this observation has no zero-point offset of its own.
Other absolute datasets in the same model (Hipparcos, earlier Gaia releases,
HST/FGS) carry their offsets *to* DR4 — the same arrangement as a single
reference timescale with every other clock converted into it. (`G23HObs`
does not yet carry a DR3→DR4 offset.) Several DR4 sources in one system —
the two components of a resolved wide pair, say — therefore share the frame
with nothing to tie, and their relative astrometry is kept whole.

Under an absolute frame the observation's reference-point variables
(`ra_offset_mas`, `dec_offset_mas`, `pmra`, `pmdec`, `ref_epoch`) must **not**
be declared, and the model refuses to build if any is: a second position or
proper motion here would either double count the motion or silently override
the frame, the same rule `G23HObs` follows for proper motion. `ref` must be
the whole-system `Barycentre`, because the frame describes the barycentre and
the excursion has to be measured from it.

The DR4 position is known only to a fraction of a mas, while the system's
`ra`/`dec` are in degrees. Write them as mas offsets from a catalogue
position (the tangent point is a convenient one) and derive the angles:

    Δra_mas  ~ Normal(0, 1000)
    Δdec_mas ~ Normal(0, 1000)
    ra  = \$ra0 + Δra_mas / (3.6e6 * cosd(\$dec0))
    dec = \$dec0 + Δdec_mas / 3.6e6

The same goes for the anchor variables of an [`AnchoredFrame`](@ref).

The tangent point is a property of the data, not a parameter: it comes from
the table's `ra0`/`dec0` columns (which DR4 repeats on every row of a source,
and which must therefore be constant) or from `tangent_point=(ra0, dec0)`.
It is required under an absolute frame and ignored otherwise; giving both
the columns and the keyword with different values is an error.

The excursion PlanetOrbits reports (`raoff`/`decoff` from the barycentre)
is a pair of gnomonic coordinates about the barycentre's direction. It is
turned back into a direction on the sphere and *that* is projected about the
tangent point — exactly, with no small-angle step. Simply adding it to the
projected barycentre would mix two tangent planes, an error of order
`|excursion| · |barycentre − tangent point| · tan δ`: sub-µas for a compact
orbit, but 7 µas for a 1″ excursion at δ = 41° and ~2 mas for 20″, i.e. for
the resolved components of a wide pair. `detrend` acts on the excursion
before that step, exactly as under a parallax-only frame.

# Parallax factors
`f_al` is Gaia's own `parallax_factor_al`, taken at face value: this
observation consumes SSB observables plus explicit parallax factors, and
never observer-aware observables. Every absolute-astrometry observation type
does one or the other, never both, and which one is literal code in the type
so that it can be reviewed per type.

What Gaia's factors omit is the annual–orbital (Kopeikin) coupling — the
dependence of the parallax factor on the *companion's* line-of-sight depth,
which is `≈ 4.85 · z[AU] / d[pc]²` µas per AU of observer displacement. For
any DR4 target that is sub-µas, well below the per-transit precision, so the
face-value factors are exact enough. PlanetOrbits' observer-aware
observables exist for the cases where it is not.

What *is* kept under an absolute frame is the target's own distance: the
parallax multiplying `f_al` is the target's, `1000 / (d + Δz)`, not the
barycentre's. The difference is `≈ ϖ² Δz / 2.06×10⁸` mas — 1e-8 of the
parallax for a planet an AU out, ~1e-4 for a component of a few-hundred-au
pair at 13 pc. Under a parallax-only frame the system's constant `plx` is
used, as before.

# `detrend`
With `detrend=true` the linear (constant + slope) part of the
target-versus-reference excursion is removed before it enters the model, so
only the curvature does. That breaks the degeneracy between the fitted
proper motion and a wide companion, and makes the reference-point position
and proper motion — this observation's variables, or the system's frame
under an absolute frame — describe the *photocentre* rather than the
barycentre.

# Bright-star calibration terms

Two terms that Gaia's calibration leaves in the abscissae are modelled along
with the orbit. Both matter for stars brighter than G ≈ 6–7 and cost a faint
star nothing. Both are on by default for a table made by
[`reduce_dr4_transits`](@ref), and off for one without the columns they need
(a simulation, or a reduction of your own). `fov_offsets=true` or
`subpixel=true` on such a table is an error.

**Field-of-view offsets** (`fov_offsets`, needs a `fov` column of 1s and 2s).
A constant along-scan offset per field of view,

    w += fov_common_mas ± fov_diff_mas / 2      (+ for fov 2, − for fov 1)

**Sub-pixel sinusoid** (`subpixel`, needs the `subpixel_…` columns). The
periodic error of the CCD centroids in their along-scan pixel phase, with four
coefficients [mas]: `subpixel_sin_fov1`, `subpixel_cos_fov1`,
`subpixel_sin_fov2`, `subpixel_cos_fov2`. The reduction has already removed its
best estimate from the abscissae. Here the coefficients are free, constrained
by the differences between CCDs within each transit (a term the reduction
summarizes and this likelihood adds), and a change in them moves every abscissa
by that transit's mean phase term. `subpixel=false` holds them at the
reduction's estimates. To leave the sinusoid out altogether, reduce the data
with `reduce_dr4_transits(ccd; subpixel=false)`.

# Variables

Without a `variables` block, the observation defines what these terms need:

    astrometric_jitter ~ LogUniform(1e-4, 10)
    fov_common_mas ~ dr4_fov_offset_prior(G; bp_rp).common
    fov_diff_mas   ~ dr4_fov_offset_prior(G; bp_rp).diff
    subpixel_sin_fov1 ~ Normal(0, 1)      # and the other three

`G` defaults to the table's median `g_mag`. [`dr4_fov_offset_prior`](@ref)
depends on colour for bright stars, so give `bp_rp` if you know it. With both
terms off the default block is empty, as it always was.

**Your own `variables` block replaces the default one**, so it must declare
the variables of the terms that are on:

    p = dr4_fov_offset_prior(G; bp_rp)
    variables = @variables begin
        astrometric_jitter ~ LogUniform(1e-4, 10)
        fov_common_mas ~ p.common
        fov_diff_mas ~ p.diff
        subpixel_sin_fov1 ~ Normal(0, 1)
        subpixel_cos_fov1 ~ Normal(0, 1)
        subpixel_sin_fov2 ~ Normal(0, 1)
        subpixel_cos_fov2 ~ Normal(0, 1)
        # … and the reference point, under a parallax-only frame
    end

A block that misses one, or declares one whose term is off, is an error at
construction.

`astrometric_jitter` [mas] adds in quadrature to the per-transit formal
error. Under a parallax-only frame `ra_offset_mas`, `dec_offset_mas`,
`pmra`, `pmdec`, `ref_epoch` define the reference-point motion; under an
absolute frame they are the system's job and are rejected here (see above).
The parallax comes from the system block in both cases.

# Blended sources

`target` is what the *catalog source* is, and a catalog source is not
generally a body: it is whatever flux the pipeline blended into one
centroid. `Photocentre` (the default) is the whole system's flux-weighted
point; `Photocentre(:G, (Aa, Ab))` is the point over a named subset.

Two sources in a 2+2 quadruple — two tight pairs several arcseconds apart,
so that only intra-pair blending is possible — are two instances of this
observation, each with its own nuisance parameters, sharing the system's
`plx` and frame:

    System(name=:quad, bodies=(Aa, Ab, Ba, Bb, wide), observations=(
        GaiaDR4AstromObs(scans_A; target=Photocentre(:G, (Aa, Ab)),
                         ref=Barycentre, name="srcA", variables=@variables begin
                             ra_offset_mas ~ Normal(0, 100); dec_offset_mas ~ Normal(0, 100)
                             pmra ~ Normal(0, 100); pmdec ~ Normal(0, 100); ref_epoch = 57388.5
                         end),
        GaiaDR4AstromObs(scans_B; target=Photocentre(:G, (Ba, Bb)),
                         ref=Barycentre, name="srcB", variables=…),
    ), variables=…)

Each source's modelled signal then carries *both* its pair's wide-orbit
motion and the intra-pair photocentric wobble, because a photocentre is one
dot product over absolute body states — there is no per-level bookkeeping to
get wrong. Bodies declare `flux_G` in their own blocks; setting the host's
to 1.0 makes the others contrast ratios.

Membership that is not structurally fixed — a sampled resolved-flag, a
scan-angle-dependent window — is not expressible as a static spec, and is
not meant to be: an observation of that kind reads
`PlanetOrbits.fluxes(sys, band)` and builds its own `WeightedPoint` per draw
or per epoch.
"""
struct GaiaDR4AstromObs{TTable<:Table,TT,TR} <: AbstractObs
    table::TTable
    priors::Priors
    derived::Derived
    target::TT
    ref::TR
    name::String
    detrend::Bool
    # Precomputed detrending coefficients: with the epochs fixed, the
    # least-squares constant and slope of any excursion are two dot products.
    detrend_Δt::Vector{Float64}
    detrend_inv_N::Float64
    detrend_inv_sum_Δt²::Float64
    # Per-transit constants of the data, hoisted out of the per-sample loops.
    # The scan geometry and formal errors are fixed at construction, so the
    # projection's sincos and the Gaussian normalization's inputs are data,
    # not per-sample work (the sincos alone was 10% of the DR4 primal).
    #
    # These are also the *only* place ψ is ever in radians: `table` keeps the
    # user's degrees verbatim, so reconstructing an observation from its own
    # table (`likeobj_from_epoch_subset`, `generate_from_params`) can never
    # double-convert. Anything downstream that needs the projection — the
    # plotting extension included — must read these, not `table.scan_pos_angle`.
    sinψ::Vector{Float64}
    cosψ::Vector{Float64}
    # Outlier handling as arithmetic rather than a branch: `w` is 1 for kept
    # transits and 0 for flagged ones, so the residual loop stays branch-free
    # and vectorizes. Flagged rows may carry NaN centroids/errors in real DR4
    # tables, and NaN·0 = NaN — so `b_al` and `σ²` are *sanitized* copies
    # (flagged rows read 0 and 1), while `table` keeps the data verbatim.
    w::Vector{Float64}
    b_al::Vector{Float64}
    σ²::Vector{Float64}
    invσ²::Vector{Float64}    # w/σ², i.e. already zero on flagged rows
    n_eff::Float64            # Σw
    # -½ Σ w·log(2π σ²): the whole normalization term when no jitter is
    # sampled, which is the production fast path (per-transit noise estimated
    # robustly up front rather than fit).
    lognorm0::Float64
    # The tangent point (ra0, dec0) [deg] the local-plane coordinates
    # `centroid_pos_al` are counted from, or `nothing` when neither the table
    # nor the caller says. Read only under an absolute frame, where the
    # reference point is the frame's direction projected about it; a
    # parallax-only model never touches it. See `_dr4_tangent_point`.
    tangent_point::Union{Nothing,NTuple{2,Float64}}
    # The tangent point's unit vector and local east/north axes, (u0, e_α0,
    # e_δ0) flattened, hoisted for the same reason as `sinψ`/`cosψ`: data,
    # not per-sample work. NaN when there is no tangent point.
    tangent_basis::NTuple{9,Float64}
    # The bright-star calibration terms, as data (see the docstring).
    fov_offsets::Bool
    subpixel::Bool
    # +½ on the following field of view, −½ on the preceding one.
    fov_half::Vector{Float64}
    subpixel_terms::_DR4SubpixelTerms
end

# The sinusoid's four coefficients, in the order every 4-tuple below uses, and
# the two offsets.
const DR4_SUBPIXEL_VARS = (:subpixel_sin_fov1, :subpixel_cos_fov1,
                           :subpixel_sin_fov2, :subpixel_cos_fov2)
const DR4_FOV_VARS = (:fov_common_mas, :fov_diff_mas)

const dr4_cols = (:epoch, :scan_pos_angle, :parallax_factor_al,
                  :centroid_pos_al, :centroid_pos_error_al)

# The observation variables that define the reference point under a
# parallax-only frame. Under an absolute frame the system block owns all of
# them, and declaring any here is a build-time error (`check_siblings`).
const DR4_REFPOINT_VARS = (:ra_offset_mas, :dec_offset_mas, :pmra, :pmdec, :ref_epoch)

"""
The tangent point `(ra0, dec0)` [deg] of a DR4 table, from its `ra0`/`dec0`
columns or the `tangent_point` keyword, or `nothing` if neither gives one.

DR4 repeats the per-source tangent point on every row ("ra0 and dec0 are
always the same for all transits of a given source_id"), so a column that
varies means the table mixes sources or has been edited, and that is an
error rather than something to average over. Both sources at once must
agree exactly: the keyword exists for tables that lack the columns, not to
override them.
"""
function _dr4_tangent_point(table, tangent_point)
    has_ra0 = hasproperty(table, :ra0)
    has_dec0 = hasproperty(table, :dec0)
    has_ra0 == has_dec0 || error(
        "GaiaDR4AstromObs: the table has a `$(has_ra0 ? :ra0 : :dec0)` column but no " *
        "`$(has_ra0 ? :dec0 : :ra0)` column. The tangent point is a pair; supply both " *
        "columns, or drop both and pass `tangent_point=(ra0, dec0)` [deg].")
    from_cols = if has_ra0
        ra0s = table.ra0
        dec0s = table.dec0
        (allequal(ra0s) && allequal(dec0s)) || error(
            "GaiaDR4AstromObs: the `ra0`/`dec0` columns are not constant. DR4 gives one " *
            "tangent point per source and repeats it on every transit, so a varying " *
            "column means this table mixes sources (or NaNs have crept in). One " *
            "observation is one source: split the table by `source_id`.")
        (Float64(first(ra0s)), Float64(first(dec0s)))
    else
        nothing
    end
    from_kw = if tangent_point === nothing
        nothing
    else
        length(tangent_point) == 2 || error(
            "GaiaDR4AstromObs: `tangent_point` takes `(ra0, dec0)` in degrees; got " *
            "$(repr(tangent_point)).")
        (Float64(tangent_point[1]), Float64(tangent_point[2]))
    end
    if from_cols !== nothing && from_kw !== nothing && from_cols != from_kw
        error("GaiaDR4AstromObs: `tangent_point=$(from_kw)` disagrees with the table's " *
              "own `ra0`/`dec0` = $(from_cols). The tangent point is where the data's " *
              "local-plane coordinates are counted from, so it is fixed by the table; " *
              "drop the keyword.")
    end
    tp = from_cols !== nothing ? from_cols : from_kw
    if tp !== nothing
        ra0, dec0 = tp
        (isfinite(ra0) && isfinite(dec0) && -90 <= dec0 <= 90) || error(
            "GaiaDR4AstromObs: the tangent point (ra0, dec0) = $(tp) is not a valid " *
            "direction in degrees.")
    end
    return tp
end

function GaiaDR4AstromObs(observations;
                          target=Photocentre, ref=Barycentre,
                          name="GaiaDR4",
                          detrend::Bool=false,
                          tangent_point=nothing,
                          fov_offsets::Union{Nothing,Bool}=nothing,
                          subpixel::Union{Nothing,Bool}=nothing,
                          G::Union{Nothing,Real}=nothing,
                          bp_rp::Union{Nothing,Real}=nothing,
                          variables::Union{Nothing,Tuple{Priors,Derived}}=nothing)
    # Collect every column up front: a multithreaded `CSV.read` hands back
    # `ChainedVector`s, and the per-transit indexing below asserts on them.
    # See `materialize_cols`.
    table = materialize_cols(Table(observations))
    if hasproperty(table, :obs_time_tcb) && !hasproperty(table, :epoch)
        any(v -> v isa AbstractVector, table.obs_time_tcb) && error(
            "GaiaDR4AstromObs \"$name\": `obs_time_tcb` holds arrays, so this is the archive's " *
            "per-CCD table. Reduce it to one abscissa per transit first: " *
            "`GaiaDR4AstromObs(reduce_dr4_transits(table); …)`.")
        bary = hasproperty(table, :obs_time_bary_corr) ? _dr4_float.(table.obs_time_bary_corr) : 0.0
        table = Table(table; epoch=_dr4_time_mjd.(table.obs_time_tcb, bary))
    end
    equal_length_cols(table) ||
        error("The columns in the input data do not all have the same length")
    issubset(dr4_cols, Tables.columnnames(table)) ||
        error("Expected columns $dr4_cols")
    any(v -> v isa AbstractVector, table.centroid_pos_al) && error(
        "GaiaDR4AstromObs \"$name\": `centroid_pos_al` holds arrays, so this is the archive's " *
        "per-CCD table. Reduce it to one abscissa per transit first: " *
        "`GaiaDR4AstromObs(reduce_dr4_transits(table); …)`.")
    if hasproperty(table, :transit_id) && !allunique(table.transit_id)
        @warn "GaiaDR4AstromObs \"$name\": the table repeats `transit_id`s, so it looks like " *
              "one row per CCD observation. Those share their attitude error and are not " *
              "independent measurements. Reduce them to one abscissa per transit with " *
              "`reduce_dr4_transits`."
    end
    table = table[sortperm(vec(table.epoch))]

    ep = table.epoch
    Δt = collect((ep .- sum(ep) / length(ep)) ./ PlanetOrbits.year2day_julian)
    t, r = refspec(target), refspec(ref)

    # ψ is ingested in degrees (the archive's own unit) and converted here,
    # once. `sind`/`cosd` rather than `sin(deg2rad(·))`: the argument
    # reduction is exact on the degree scale, so a scan angle that is a whole
    # number of degrees projects exactly.
    sinψ = collect(Float64, sind.(table.scan_pos_angle))
    cosψ = collect(Float64, cosd.(table.scan_pos_angle))
    w = hasproperty(table, :outlier_flag) ?
        collect(Float64, table.outlier_flag .== 0) : ones(Float64, length(ep))
    b_al = collect(Float64, table.centroid_pos_al)
    σ² = collect(Float64, table.centroid_pos_error_al) .^ 2
    # Sanitize flagged rows (see the field comment): their values are never
    # *used* — every read is multiplied by w = 0 — but they must be finite.
    @. b_al = ifelse(w == 0, 0.0, b_al)
    @. σ² = ifelse(w == 0, 1.0, σ²)
    invσ² = w ./ σ²
    lognorm0 = -sum(w .* log.(2π .* σ²)) / 2
    tp = _dr4_tangent_point(table, tangent_point)
    tangent_basis = tp === nothing ? ntuple(_ -> NaN, 9) : _dr4_tangent_basis(tp...)

    has_fov = hasproperty(table, :fov)
    has_subpixel = has_fov && all(c -> hasproperty(table, c), DR4_SUBPIXEL_COLS)
    use_fov = something(fov_offsets, has_fov)
    use_subpixel = something(subpixel, has_subpixel)
    use_fov && !has_fov && error(
        "GaiaDR4AstromObs \"$name\": `fov_offsets=true` needs a `fov` column (1 or 2 for " *
        "each transit). `reduce_dr4_transits` adds it.")
    use_subpixel && !has_subpixel && error(
        "GaiaDR4AstromObs \"$name\": `subpixel=true` needs the `fov` and `subpixel_…` columns " *
        "that `reduce_dr4_transits(ccd; subpixel=true)` adds.")
    has_fov && !all(in((1, 2)), table.fov) && error(
        "GaiaDR4AstromObs \"$name\": the `fov` column must hold only 1 and 2.")
    fov_half = use_fov ? Float64[f == 2 ? 0.5 : -0.5 for f in table.fov] : Float64[]
    terms = use_subpixel ? _DR4SubpixelTerms(table, table.fov, w) : _DR4SubpixelTerms()
    if variables === nothing
        variables = _dr4_default_variables(table, name, use_fov, use_subpixel, G, bp_rp)
    end
    (priors, derived) = variables
    _dr4_check_calibration_vars(priors, derived, name, use_fov, use_subpixel)
    return GaiaDR4AstromObs{typeof(table),typeof(t),typeof(r)}(
        table, priors, derived, t, r, String(name), detrend,
        Δt, 1.0 / length(ep), 1.0 / sum(Δt .^ 2),
        sinψ, cosψ, w, b_al, σ², invσ², sum(w), lognorm0,
        tp, tangent_basis, use_fov, use_subpixel, fov_half, terms)
end

export GaiaDR4AstromObs

# What the observation defines when the caller gives no `variables` block.
function _dr4_default_variables(table, name, use_fov, use_subpixel, G, bp_rp)
    variables = (Priors(), Derived())
    (use_fov || use_subpixel) || return variables
    variables = vcat(variables, @variables begin
        astrometric_jitter ~ LogUniform(1e-4, 10)
    end)
    if use_fov
        if G === nothing
            hasproperty(table, :g_mag) || error(
                "GaiaDR4AstromObs \"$name\": the prior on the field-of-view offsets depends " *
                "on the star's magnitude, and the table has no `g_mag` column to take it " *
                "from. Pass `G=` (and `bp_rp=`, if you know it).")
            G = Statistics.median(table.g_mag)
        end
        prior = dr4_fov_offset_prior(G; bp_rp)
        variables = vcat(variables, @variables begin
            fov_common_mas ~ prior.common
            fov_diff_mas ~ prior.diff
        end)
    end
    if use_subpixel
        prior = Normal(0, DR4_SUBPIXEL_PRIOR_SD)
        variables = vcat(variables, @variables begin
            subpixel_sin_fov1 ~ prior
            subpixel_cos_fov1 ~ prior
            subpixel_sin_fov2 ~ prior
            subpixel_cos_fov2 ~ prior
        end)
    end
    return variables
end

# A hand-written block replaces the defaults, so it can leave a term without its
# variables, or declare variables nothing reads. Both are refused: the first
# would drop the term in silence, the second would sample a prior.
function _dr4_check_calibration_vars(priors, derived, name, use_fov, use_subpixel)
    declared = Symbol[collect(keys(priors.priors))...; collect(keys(derived.variables))...]
    for (on, vars, flag, what, lines) in (
        (use_fov, DR4_FOV_VARS, "fov_offsets", "field-of-view offsets",
            "    fov_common_mas ~ p.common      # p = dr4_fov_offset_prior(G; bp_rp)\n" *
            "    fov_diff_mas ~ p.diff"),
        (use_subpixel, DR4_SUBPIXEL_VARS, "subpixel", "sub-pixel sinusoid",
            join(("    $v ~ Normal(0, 1)" for v in DR4_SUBPIXEL_VARS), "\n")))
        if on
            absent = [v for v in vars if !(v in declared)]
            isempty(absent) || error("""
                GaiaDR4AstromObs "$name": the $what (`$flag`) need \
                $(join(("`" .* string.(absent) .* "`"), ", ")), and this observation's \
                `variables` block does not declare them.

                Your own block replaces the default one, so add the lines yourself:

                $lines

                or pass `$flag=false`.""")
        else
            extra = [v for v in vars if v in declared]
            isempty(extra) || error("""
                GaiaDR4AstromObs "$name": the `variables` block declares \
                $(join(("`" .* string.(extra) .* "`"), ", ")), but the $what are off \
                (`$flag`), so nothing would read them. Use a table from \
                `reduce_dr4_transits`, with `$flag` left on, or remove them.""")
        end
    end
    return nothing
end

refspecs(obs::GaiaDR4AstromObs) = (obs.target, obs.ref)

# The absolute-frame contract, checked once when the observation joins a
# system — the constructor cannot know which frame that system will have.
# Nothing to check for a parallax-only or frame-free system: that path is the
# one this observation always had.
function check_siblings(obs::GaiaDR4AstromObs, @nospecialize(all_obs), ctx)
    # A partial frame never gets this far (the `System` constructor rejects
    # it), so `ra` present means the full absolute frame.
    :ra in ctx.framevars || return nothing
    declared = Symbol[collect(keys(obs.priors.priors))...;
                      collect(keys(obs.derived.variables))...]
    clash = [v for v in DR4_REFPOINT_VARS if v in declared]
    isempty(clash) || error("""
        System $(ctx.name): GaiaDR4AstromObs "$(obs.name)" declares \
        $(join(("`" .* string.(clash) .* "`"), ", ")), but the system has an absolute \
        frame.

        Under an absolute frame the system block owns the barycentre's position and \
        proper motion (`ra`, `dec`, `pmra`, `pmdec` at `ref_epoch`), and this \
        observation's reference point is that frame, propagated by PlanetOrbits and \
        projected about the data's tangent point. A second position or proper motion \
        here would either double count the motion or override the frame, so it is \
        refused rather than silently resolved one way.

        Remove $(join(("`" .* string.(clash) .* "`"), ", ")) from this observation's \
        `variables`. The absolute frame is DR4's own: the system's `ra`/`dec` are the \
        barycentre's DR4 position, so there is no separate DR4 zero point to fit. \
        Write them as mas offsets from a catalogue position, e.g. \
        `Δra_mas ~ Normal(0, 1000)`, `ra = \$ra0 + Δra_mas / (3.6e6 * cosd(\$dec0))`. \
        To keep the linear reference-point model instead, define `plx` alone in the \
        system block (a parallax-only frame).
        """)
    obs.tangent_point === nothing && error("""
        System $(ctx.name): GaiaDR4AstromObs "$(obs.name)" has no tangent point, and the \
        system has an absolute frame.

        DR4's `centroid_pos_al` is a local-plane coordinate counted from a fixed \
        tangent point (`ra0`, `dec0` in the epoch-astrometry table). Under an absolute \
        frame the model predicts the barycentre's propagated direction and must project \
        it about that same point, so the point has to come from the data. Keep the \
        table's `ra0`/`dec0` columns, or pass `tangent_point=(ra0, dec0)` [deg] to \
        `GaiaDR4AstromObs`.
        """)
    obs.ref isa BarycentreSpec{()} || error("""
        System $(ctx.name): GaiaDR4AstromObs "$(obs.name)" has `ref=$(obs.ref)`, but the \
        system has an absolute frame.

        The absolute frame describes the whole system's barycentre, and this \
        observation adds the excursion of `target` *from `ref`* to the frame's \
        propagated track — so `ref` must be that barycentre. Use `ref=Barycentre`.
        """)
    return nothing
end

function likeobj_from_epoch_subset(obs::GaiaDR4AstromObs, inds)
    return GaiaDR4AstromObs(obs.table[inds, :, 1];
        target=obs.target, ref=obs.ref, obs.name, obs.detrend,
        tangent_point=obs.tangent_point,
        obs.fov_offsets, obs.subpixel,
        variables=(obs.priors, obs.derived))
end

# ---------------------------------------------------
# The bright-star calibration terms
# ---------------------------------------------------

# The sinusoid's coefficients relative to the reduction's estimates.
@inline _dr4_subpixel_delta(obs, θ_obs) =
    SVector(θ_obs.subpixel_sin_fov1, θ_obs.subpixel_cos_fov1,
        θ_obs.subpixel_sin_fov2, θ_obs.subpixel_cos_fov2) - obs.subpixel_terms.ref

# Add both terms to the modelled abscissae. `hasproperty` on θ is a
# compile-time constant, and the constructor guarantees that the variables are
# declared exactly when the term is on.
@inline function _dr4_add_calibration!(along_scan, obs, θ_obs)
    if hasproperty(θ_obs, :fov_common_mas)
        o = θ_obs.fov_common_mas
        Δ = θ_obs.fov_diff_mas
        h = obs.fov_half
        @inbounds @simd for i in eachindex(h)
            along_scan[i] += o + Δ * h[i]
        end
    end
    if hasproperty(θ_obs, :subpixel_sin_fov1)
        d = _dr4_subpixel_delta(obs, θ_obs)
        d1, d2, d3, d4 = d
        s1, c1, s2, c2 = obs.subpixel_terms.design
        @inbounds @simd for i in eachindex(s1)
            along_scan[i] += d1 * s1[i] + d2 * c1[i] + d3 * s2[i] + d4 * c2[i]
        end
    end
    return along_scan
end

# The within-transit log-likelihood of the sinusoid's coefficients, up to a
# constant.
@inline function _dr4_subpixel_ln_like(obs, θ_obs, ::Type{T}) where {T}
    hasproperty(θ_obs, :subpixel_sin_fov1) || return zero(T)
    d = _dr4_subpixel_delta(obs, θ_obs)
    t = obs.subpixel_terms
    return T(t.score ⋅ d - (d ⋅ (t.info * d)) / 2)
end

# ---------------------------------------------------
# The absolute-frame reference point
# ---------------------------------------------------

@inline _dr4_isabs(::PlanetOrbits.AbsoluteFrame) = true
@inline _dr4_isabs(::PlanetOrbits.AbstractFrame) = false

const _DR4_RAD2MAS = rad2deg(1.0) * 3_600_000

"""
The unit vector `u0` of the tangent point `(α0, δ0)` [deg] and its local
east and north axes `e_α0`, `e_δ0`, flattened as a 9-tuple — the basis
[`_dr4_project`](@ref) projects onto.
"""
function _dr4_tangent_basis(α0, δ0)
    sα, cα = sincosd(α0)
    sδ, cδ = sincosd(δ0)
    return (cδ * cα, cδ * sα, sδ,          # u0
            -sα, cα, 0.0,                  # e_α0, toward increasing α
            -sδ * cα, -sδ * sα, cδ)        # e_δ0, toward increasing δ
end

"""
    _dr4_project(r, x, y, basis)

Gnomonic coordinates `(ξ, η)` [mas] about the tangent point of the direction
whose gnomonic coordinates about the direction of `r` are `(x, y)` [mas]. `r`
is the barycentre's propagated position, [`frame_position`](@ref)`(sol)`
(any length unit; only its direction is used), and `basis` is the tangent
point's [`_dr4_tangent_basis`](@ref).

Gnomonic coordinates are central projection: `(x, y)` about a direction `u`
with local axes `e_α`, `e_δ` name the ray through `u + x e_α + y e_δ` (x, y in
radians). Projecting that ray about the tangent point is

    ξ = (R ⋅ e_α0) / (R ⋅ u0),   η = (R ⋅ e_δ0) / (R ⋅ u0)

and the normalization of `R` cancels. Both steps are exact, so the result is
the target's gnomonic position about the tangent point whatever the size of
the excursion or of the barycentre's offset from the tangent point — the
first-order alternative, `gnomonic(α, δ) + (x, y)`, mixes two tangent planes
and is wrong by `~ |(x, y)| ⋅ |(α, δ) − (α0, δ0)| ⋅ tan δ` (see the
"Reference point" section of [`GaiaDR4AstromObs`](@ref)). With `x = y = 0` it
is the gnomonic projection of `r`'s direction itself.

The barycentre's triad is built from `r = (rx, ry, rz)` arithmetically, with
no transcendental: with `d = |r|` and `ρ = √(rx² + ry²)`,
`u = r/d`, `e_α = (-ry, rx, 0)/ρ` and `e_δ = u × e_α = (-rz rx, -rz ry, ρ²)/(dρ)`
— the same axes `frame_ra`/`frame_dec` would give through
`sincosd`, since `frame_position` reproduces those two exactly. `R` is
scaled by `d` below so that only one division by `ρ` remains. (The triad is
undefined exactly at a celestial pole, `ρ = 0`, as right ascension is.)

ξ points toward increasing α and η toward increasing δ — the axes ψ is
measured in. The DR4 data model defines `ra0`/`dec0` as the tangent point
"from which the local plane coordinates centroid_pos_al and centroid_pos_ac
are counted". `R ⋅ e_α0` and `R ⋅ e_δ0` are differences of O(1) products
whose result is the arcsecond-scale offset; the cancellation costs ~1e-16
rad, i.e. ~2e-8 mas.
"""
@inline function _dr4_project(r, x, y, basis)
    rx, ry, rz = r[1], r[2], r[3]
    ρ = sqrt(rx * rx + ry * ry)
    d = sqrt(ρ * ρ + rz * rz)
    xr = x / _DR4_RAD2MAS
    yr = y / _DR4_RAD2MAS
    # d R = r + x d e_α + y d e_δ, unnormalized.
    a = xr * d / ρ
    b = yr * rz / ρ
    Rx = rx - a * ry - b * rx
    Ry = ry + a * rx - b * ry
    Rz = rz + yr * ρ
    u0x, u0y, u0z, ax, ay, az, dx, dy, dz = basis
    scale = _DR4_RAD2MAS / (Rx * u0x + Ry * u0y + Rz * u0z)
    return ((Rx * ax + Ry * ay + Rz * az) * scale,
            (Rx * dx + Ry * dy + Rz * dz) * scale)
end

"""
The parallax [mas] of `target` at this solution's epoch: `1000 / (d + Δz)`
for the barycentre's propagated distance `d = frame_distance(sol)` [pc] and the target's
line-of-sight offset `Δz = posz(sol, target, reference)` [AU, +receding] from
it — the inverse of [`barycentre_parallax`](@ref). For a blended photocentre
`Δz` is the flux-weighted mean, which is its parallax to first order in
`Δz/d` (the next term is ~1e-10 of the parallax for a 100 au pair at 10 pc).
"""
@inline _dr4_source_plx(sol::PlanetOrbits._AbsSol, target, reference) =
    1000 / (frame_distance(sol) + PlanetOrbits.posz(sol, target, reference) / PlanetOrbits.pc2au)

# The θ-level half of the `check_siblings` contract: `hasproperty` on the θ
# NamedTuple is a compile-time constant, so this folds to nothing on a valid
# model. It exists for contexts built by hand, which skip `System`'s checks.
@inline function _dr4_check_absolute_θ(θ_obs, name)
    if hasproperty(θ_obs, :ra_offset_mas) || hasproperty(θ_obs, :dec_offset_mas) ||
       hasproperty(θ_obs, :pmra) || hasproperty(θ_obs, :pmdec) ||
       hasproperty(θ_obs, :ref_epoch)
        _dr4_err_absolute_θ(name)
    end
    return nothing
end
@noinline _dr4_err_absolute_θ(name) = error(
    "GaiaDR4AstromObs \"$name\": this observation's variables define a reference " *
    "point ($(join(DR4_REFPOINT_VARS, ", "))), but the system has an absolute frame, " *
    "which owns it. Remove them, or define `plx` alone in the system block.")
@noinline _dr4_err_no_tangent(name) = error(
    "GaiaDR4AstromObs \"$name\": the system has an absolute frame but this observation " *
    "has no tangent point. Keep the table's `ra0`/`dec0` columns or pass " *
    "`tangent_point=(ra0, dec0)` [deg].")

"""
    simulate!(along_scan, ra_offset, dec_offset, obs, ctx)

Fill the modelled along-scan abscissae (and the RA/Dec offsets they were
projected from) for every transit. The abscissae include the bright-star
calibration terms; the RA/Dec offsets are the source's position and do not.

`ra_offset`/`dec_offset` are local-plane coordinates [mas] of the modelled
point: about the tangent point `(ra0, dec0)` under an absolute frame, and
relative to the observation's own (arbitrary) origin under a parallax-only
one — see "Reference point" in the [`GaiaDR4AstromObs`](@ref) docstring.
"""
function simulate!(along_scan, ra_offset, dec_offset, obs::GaiaDR4AstromObs, ctx::ObsContext)
    T = _system_number_type(ctx.θ_system)
    θ_obs = ctx.θ_obs
    tab = obs.table
    # A property of the frame's *type*, so every branch on it below folds at
    # compile time: each model compiles only its own reference-point path.
    absolute = _dr4_isabs(ctx.system.frame)

    if absolute
        # The excursion is accumulated from zero first, in the barycentre's
        # tangent plane; the loop after it moves the target onto the sphere
        # and projects it about the data's tangent point.
        _dr4_check_absolute_θ(θ_obs, obs.name)
        obs.tangent_point === nothing && _dr4_err_no_tangent(obs.name)
        fill!(ra_offset, zero(T))
        fill!(dec_offset, zero(T))
    else
        # Parallax-only: the reference point's own linear motion, from this
        # observation's variables. Unchanged since the v2 port.
        ref_epoch = hasproperty(θ_obs, :ref_epoch) ? θ_obs.ref_epoch : zero(T)
        ra0 = hasproperty(θ_obs, :ra_offset_mas) ? θ_obs.ra_offset_mas : zero(T)
        dec0 = hasproperty(θ_obs, :dec_offset_mas) ? θ_obs.dec_offset_mas : zero(T)
        pmra_ = hasproperty(θ_obs, :pmra) ? θ_obs.pmra : zero(T)
        pmdec_ = hasproperty(θ_obs, :pmdec) ? θ_obs.pmdec : zero(T)

        @inbounds for i in eachindex(tab.epoch)
            Δt = (tab.epoch[i] - ref_epoch) / PlanetOrbits.year2day_julian
            ra_offset[i] = ra0 + pmra_ * Δt
            dec_offset[i] = dec0 + pmdec_ * Δt
        end
    end

    # The excursion of the observed point about that reference. One call —
    # for a blended photocentre this is the flux-weighted mean of *apparent*
    # positions, not a superposition of per-companion terms, which is the
    # case v1's positional `fluxratio` vector could not represent.
    target = ref(ctx, obs.target)
    reference = ref(ctx, obs.ref)
    if obs.detrend
        sum_ra = zero(T); dot_ra = zero(T)
        sum_dec = zero(T); dot_dec = zero(T)
        @no_escape ctx.buf begin
            pra = @alloc(T, length(tab.epoch))
            pdec = @alloc(T, length(tab.epoch))
            @inbounds for i in eachindex(tab.epoch)
                sol = solutionat(ctx, i)
                pra[i] = raoff(sol, target, reference)
                pdec[i] = decoff(sol, target, reference)
                sum_ra += pra[i]; dot_ra += obs.detrend_Δt[i] * pra[i]
                sum_dec += pdec[i]; dot_dec += obs.detrend_Δt[i] * pdec[i]
            end
            mean_ra = sum_ra * obs.detrend_inv_N
            slope_ra = dot_ra * obs.detrend_inv_sum_Δt²
            mean_dec = sum_dec * obs.detrend_inv_N
            slope_dec = dot_dec * obs.detrend_inv_sum_Δt²
            @inbounds for i in eachindex(tab.epoch)
                ra_offset[i] += pra[i] - mean_ra - slope_ra * obs.detrend_Δt[i]
                dec_offset[i] += pdec[i] - mean_dec - slope_dec * obs.detrend_Δt[i]
            end
        end
    else
        accumulate_offsets!(ra_offset, dec_offset, ctx, target, reference)
    end

    if absolute
        # `ra_offset`/`dec_offset` hold the (possibly detrended) excursion,
        # gnomonic about the barycentre's apparent direction. Compose it with
        # that direction on the sphere and project about the tangent point
        # (`_dr4_project`); the parallax is the target's own at the epoch.
        basis = obs.tangent_basis
        @inbounds for i in eachindex(tab.epoch)
            sol = solutionat(ctx, i)
            ξ, η = _dr4_project(frame_position(sol),
                                ra_offset[i], dec_offset[i], basis)
            ra_offset[i] = ξ
            dec_offset[i] = η
            along_scan[i] = ξ * obs.sinψ[i] + η * obs.cosψ[i] +
                            _dr4_source_plx(sol, target, reference) * tab.parallax_factor_al[i]
        end
    else
        plx = ctx.θ_system.plx
        @inbounds @simd for i in eachindex(tab.epoch)
            along_scan[i] = ra_offset[i] * obs.sinψ[i] + dec_offset[i] * obs.cosψ[i] +
                            plx * tab.parallax_factor_al[i]
        end
    end
    _dr4_add_calibration!(along_scan, obs, θ_obs)
    return (; along_scan, ra_offset, dec_offset, epochs=tab.epoch)
end

"""
    _dr4_sky_track(obs, posys, sols, epochs, θ_system, θ_obs; keplerian_mult=1)

The modelled sky position of `obs.target` at each solution in `sols` (taken
at `epochs` [MJD]), split the way the likelihood combines it:
`(; ξ, η, ϖ)`, the local-plane position without parallax [mas] and the
parallax [mas] that multiplies the parallax factors. The along-scan
prediction is `ξ sin ψ + η cos ψ + ϖ f_al`.

It is the reference-point model of [`simulate!`](@ref) evaluated on an
arbitrary epoch grid, so that a plotted sky track (`skytrackplot`) and the
likelihood cannot disagree: under an absolute frame the excursion is composed
with the propagated frame on the sphere and projected about the tangent
point, with the target's own epoch parallax; under a parallax-only frame it
is the observation's straight line plus the excursion, at the constant
`plx`. `keplerian_mult` scales the excursion of `target` from `ref` (the
plots' exaggeration knob). No detrending is applied.
"""
function _dr4_sky_track(obs::GaiaDR4AstromObs, posys, sols, epochs, θ_system, θ_obs;
                        keplerian_mult=1.0)
    length(sols) == length(epochs) || throw(ArgumentError(
        "_dr4_sky_track: $(length(sols)) solutions for $(length(epochs)) epochs"))
    target = resolveref(posys, obs.target)
    reference = resolveref(posys, obs.ref)
    n = length(epochs)
    ξ = Vector{Float64}(undef, n)
    η = Vector{Float64}(undef, n)
    ϖ = Vector{Float64}(undef, n)
    if _dr4_isabs(posys.frame)
        _dr4_check_absolute_θ(θ_obs, obs.name)
        obs.tangent_point === nothing && _dr4_err_no_tangent(obs.name)
        for (i, sol) in enumerate(sols)
            ξ[i], η[i] = _dr4_project(frame_position(sol),
                keplerian_mult * raoff(sol, target, reference),
                keplerian_mult * decoff(sol, target, reference), obs.tangent_basis)
            ϖ[i] = _dr4_source_plx(sol, target, reference)
        end
    else
        ref_epoch = hasproperty(θ_obs, :ref_epoch) ? θ_obs.ref_epoch : 0.0
        ra0 = hasproperty(θ_obs, :ra_offset_mas) ? θ_obs.ra_offset_mas : 0.0
        dec0 = hasproperty(θ_obs, :dec_offset_mas) ? θ_obs.dec_offset_mas : 0.0
        pmra_ = hasproperty(θ_obs, :pmra) ? θ_obs.pmra : 0.0
        pmdec_ = hasproperty(θ_obs, :pmdec) ? θ_obs.pmdec : 0.0
        for (i, sol) in enumerate(sols)
            Δt = (epochs[i] - ref_epoch) / PlanetOrbits.year2day_julian
            ξ[i] = ra0 + pmra_ * Δt + keplerian_mult * raoff(sol, target, reference)
            η[i] = dec0 + pmdec_ * Δt + keplerian_mult * decoff(sol, target, reference)
            ϖ[i] = θ_system.plx
        end
    end
    return (; ξ, η, ϖ)
end

function simulate(obs::GaiaDR4AstromObs, ctx::ObsContext)
    T = _system_number_type(ctx.θ_system)
    L = length(obs.table.epoch)
    return simulate!(Vector{T}(undef, L), Vector{T}(undef, L), Vector{T}(undef, L), obs, ctx)
end

function ln_like(obs::GaiaDR4AstromObs, ctx::ObsContext)
    T = _system_number_type(ctx.θ_system)
    ll = _dr4_subpixel_ln_like(obs, ctx.θ_obs, T)
    L = length(obs.table.epoch)
    @no_escape ctx.buf begin
        along_scan = @alloc(T, L)
        ra_offset = @alloc(T, L)
        dec_offset = @alloc(T, L)
        simulate!(along_scan, ra_offset, dec_offset, obs, ctx)
        # `hasproperty` on the θ NamedTuple is a compile-time constant, so
        # this branch folds and each model compiles only its own loop.
        if hasproperty(ctx.θ_obs, :astrometric_jitter)
            jitter² = ctx.θ_obs.astrometric_jitter^2
            # log(2πσ²) = log2π + log(σ²), with the constant hoisted across
            # the loop and the remaining log through the branch-free kernel
            # (Float64 only — Duals fall back to Base.log inside `vlog`).
            ll -= T(obs.n_eff * log(2π) / 2)
            @inbounds @simd for i in 1:L
                σ² = jitter² + obs.σ²[i]
                resid = obs.b_al[i] - along_scan[i]
                ll -= obs.w[i] * (resid^2 / σ² + PlanetOrbits.vlog(σ²)) / 2
            end
        else
            # No jitter sampled: the whole normalization is data, computed at
            # construction, and the loop is two flops and a muladd per
            # transit. This is the production fast path for pipelines that
            # estimate per-transit noise robustly instead of fitting it.
            ll += T(obs.lognorm0)
            @inbounds @simd for i in 1:L
                resid = obs.b_al[i] - along_scan[i]
                ll -= resid^2 * obs.invσ²[i] / 2
            end
        end
    end
    return ll
end

function generate_from_params(obs::GaiaDR4AstromObs, ctx::ObsContext; add_noise)
    sim = simulate(obs, ctx)
    tab = Table(obs.table)
    al = copy(sim.along_scan)
    if add_noise
        al .+= randn.() .* tab.centroid_pos_error_al
    end
    newtab = Table(tab; centroid_pos_al=al)
    if hasproperty(ctx.θ_obs, :subpixel_sin_fov1)
        newtab = _dr4_simulate_subpixel(newtab, obs, ctx.θ_obs, add_noise)
    end
    return GaiaDR4AstromObs(newtab; target=obs.target, ref=obs.ref, obs.name, obs.detrend,
        tangent_point=obs.tangent_point, obs.fov_offsets, obs.subpixel,
        variables=(obs.priors, obs.derived))
end

# The within-transit information that goes with simulated abscissae. A transit's
# score about the reference coefficients has mean `H d` and covariance `H` when
# the true ones are `ref + d`.
function _dr4_simulate_subpixel(tab, obs, θ_obs, add_noise)
    d = _dr4_subpixel_delta(obs, θ_obs)
    score = map(tab.fov, tab.subpixel_info_ss, tab.subpixel_info_sc, tab.subpixel_info_cc) do f, ss, sc, cc
        H = @SMatrix [ss sc; sc cc]
        g = H * (f == 1 ? SVector(d[1], d[2]) : SVector(d[3], d[4]))
        if add_noise
            # A Cholesky factor by hand: one or two CCDs leave `H` singular.
            l11 = sqrt(max(ss, 0.0))
            l21 = l11 > 0 ? sc / l11 : 0.0
            l22 = sqrt(max(cc - l21^2, 0.0))
            z1, z2 = randn(), randn()
            g += SVector(l11 * z1, l21 * z1 + l22 * z2)
        end
        g
    end
    return Table(tab; subpixel_score_sin=getindex.(score, 1), subpixel_score_cos=getindex.(score, 2))
end

# Gaia astrometry is reduced against AGIS's light-time-free source model
# (Lindegren et al. 2012/2021), and the catalog parameters that anchor the
# frame share that convention — so the abscissae are propagated with the same
# model. Within one Gaia window the two conventions differ by an absorbable
# linear trend plus sub-nano-arcsecond curvature, so this is about convention
# consistency with the frame anchors, not a numerically live choice. See
# `reduced_lighttime_free` in model/corrections.jl.
reduced_lighttime_free(::Type{<:GaiaDR4AstromObs}) = true

# Gaia measures one number per transit — the along-scan abscissa — so that is
# what the `:auto` correction test compares.
has_correction_impact(::Type{<:GaiaDR4AstromObs}) = true
correction_impact(obs::GaiaDR4AstromObs, a::ObsContext, b::ObsContext) =
    _simulate_impact(simulate(obs, a), simulate(obs, b), (:along_scan,),
                     _tightest(obs.table.centroid_pos_error_al))
