# ---------------------------------------------------
# From Gaia DR4's per-CCD centroids to one abscissa per transit
#
# DR4 publishes up to nine astrometric-field (AF) centroids per field-of-view
# transit. They are taken seconds apart and share their attitude error, so an
# orbit fit wants one number per transit. Two properties of the real centroids
# decide how to make it:
#
#   - They are heavy-tailed. A median is robust but discards information; the
#     location of a Student-t is equally robust and ~10% less noisy at every
#     magnitude.
#   - Bright stars keep a periodic error in the along-scan sub-pixel phase.
#     AGIS calibrates one sine/cosine pair per CCD, field of view, ~62 d and
#     gate/window class, shared by saturated and unsaturated images, so the
#     images whose cores are saturated (G ≲ 6) are left with a sinusoid of
#     0.2–0.5 mas. The CCDs of one transit sample different phases, so its four
#     coefficients (sine and cosine, per field of view) are measured by the
#     *differences between CCDs within a transit*, which an orbit cannot
#     produce.
#
# `reduce_dr4_transits` does both. The sinusoid's remaining uncertainty is
# carried to the likelihood rather than dropped: see "Sub-pixel sinusoid" in
# the `GaiaDR4AstromObs` docstring, and `_dr4_within_info` below for what each
# row of the reduced table holds.
# ---------------------------------------------------

const DR4_N_CCD = 10   # SM, AF1 … AF9: the length of the archive's per-CCD arrays

# The prior sd [mas] of each sinusoid coefficient: several times the amplitudes
# seen at G ≈ 4–5 and wider than nearly all of them at G < 3. The data pin the
# coefficients to a few hundredths of a mas, so nothing depends on its value.
const DR4_SUBPIXEL_PRIOR_SD = 1.0

# The columns the reduction adds for the sinusoid.
const DR4_SUBPIXEL_COLS = (:subpixel_sin, :subpixel_cos,
    :subpixel_sin_ref, :subpixel_cos_ref,
    :subpixel_score_sin, :subpixel_score_cos,
    :subpixel_info_ss, :subpixel_info_sc, :subpixel_info_cc)

"""
    dr4_fov(transit_id)

The field of view of a Gaia transit, read from bits 15–16 of its
`transit_id`: 1 (preceding) or 2 (following).
"""
function dr4_fov(transit_id::Integer)
    fov = 1 + Int((transit_id >> 15) & 3)
    fov in (1, 2) || error("transit_id $transit_id does not name a field of view (bits 15-16).")
    return fov
end

_dr4_float(x) = (ismissing(x) || isnothing(x)) ? NaN : Float64(x)

# An `obs_time_tcb` value as MJD. The archive's column counts nanoseconds since
# J2010.0 (JD 2455197.5), to which the barycentric correction `bary` [ns] is
# added; Julian dates are also accepted. The size of the number says which it
# is, not its type: readers often turn the archive's integers into floats.
function _dr4_time_mjd(t, bary=0.0)
    (ismissing(t) || isnothing(t) || isnan(t)) && return NaN
    abs(t) > 1e12 && return 55197.0 + (t + bary) / 86_400e9
    2.4e6 < t < 2.5e6 && return Float64(t) - 2_400_000.5
    error("`obs_time_tcb` = $t is neither nanoseconds since J2010.0 (the Gaia archive's " *
          "unit) nor a Julian date. If your times are already MJD, name the column `epoch`.")
end

_dr4_true(x) = !(ismissing(x) || isnothing(x)) && Bool(x)

# One used CCD observation.
const _DR4CCD = @NamedTuple{t::Float64, ψ::Float64, fal::Float64, x::Float64, se::Float64, u::Float64}

# The table's CCD observations, grouped by transit: `(transit_ids, ccds)` with
# only the CCDs AGIS used, and only the transits that have one. Accepts the two
# forms DR4 epoch astrometry circulates in (see `reduce_dr4_transits`).
function _dr4_group_ccds(cols, names, subpixel)
    need(nm) = nm in names ? Tables.getcolumn(cols, nm) : error(
        "reduce_dr4_transits: the table has no `$nm` column. It has: $(join(names, ", ")).")
    tid = need(:transit_id)
    any(ismissing, tid) && error("reduce_dr4_transits: `transit_id` has missing values.")
    if :source_id in names
        allequal(need(:source_id)) || error(
            "reduce_dr4_transits: the table holds more than one `source_id`. The reduction " *
            "fits per-star quantities: select one source first.")
    end
    x, se, ψ, fal = need(:centroid_pos_al), need(:centroid_pos_error_al),
                    need(:scan_pos_angle), need(:parallax_factor_al)
    usedcol = :used_by_agis_al in names ? Tables.getcolumn(cols, :used_by_agis_al) :
              :outlier_flag in names ? map(==(0), Tables.getcolumn(cols, :outlier_flag)) :
              error("reduce_dr4_transits: the table needs `used_by_agis_al` (or an " *
                    "`outlier_flag`) to say which CCD observations to use.")
    if subpixel && !(:sub_pixel_coord in names)
        error("""
            reduce_dr4_transits: the table has no `sub_pixel_coord` column, so the sub-pixel \
            sinusoid cannot be fitted.

            The archive's DR4 epoch-astrometry table carries it; keep the column when you \
            select or flatten that table. If yours really lacks it, pass `subpixel=false`. \
            For a star brighter than G ≈ 6 that leaves 0.2-0.5 mas of periodic error in \
            every CCD centroid.""")
    end
    ucol = subpixel ? Tables.getcolumn(cols, :sub_pixel_coord) : nothing

    nested = any(v -> v isa AbstractVector, x)
    # Times as MJD. `epoch` is taken as it is; see `_dr4_time_mjd` for
    # `obs_time_tcb`.
    tcol, bary = if :epoch in names
        Tables.getcolumn(cols, :epoch), nothing
    else
        need(:obs_time_tcb), :obs_time_bary_corr in names ?
                             Tables.getcolumn(cols, :obs_time_bary_corr) : nothing
    end
    tcb = !(:epoch in names)
    function time(r, k)
        v = nested && tcol[r] isa AbstractVector ? tcol[r][k] : tcol[r]
        (ismissing(v) || isnothing(v)) && return NaN
        b = bary === nothing ? 0.0 : _dr4_float(bary[r])
        return tcb ? _dr4_time_mjd(v, b) : Float64(v)
    end
    at(c, r, k) = c[r] isa AbstractVector ? c[r][k] : c[r]

    ids = Int64[]
    groups = Vector{_DR4CCD}[]
    index = Dict{Int64,Int}()
    for r in eachindex(tid)
        id = Int64(tid[r])
        if nested
            (ismissing(usedcol[r]) || ismissing(x[r])) && continue
            for (nm, c) in ((:centroid_pos_al, x), (:centroid_pos_error_al, se),
                            (:used_by_agis_al, usedcol))
                length(c[r]) == DR4_N_CCD || error(
                    "reduce_dr4_transits: transit $id has $(length(c[r])) values of `$nm`; " *
                    "the archive's per-CCD arrays have $DR4_N_CCD (SM, AF1-AF9).")
            end
            haskey(index, id) && error("reduce_dr4_transits: transit $id is listed twice.")
        end
        for k in 1:(nested ? DR4_N_CCD : 1)
            _dr4_true(at(usedcol, r, k)) || continue
            c = (; t=time(r, k), ψ=_dr4_float(at(ψ, r, k)), fal=_dr4_float(at(fal, r, k)),
                x=_dr4_float(at(x, r, k)), se=_dr4_float(at(se, r, k)),
                u=subpixel ? _dr4_float(at(ucol, r, k)) : 0.0)
            (all(isfinite, values(c)) && c.se > 0) || error(
                "reduce_dr4_transits: transit $id has a CCD observation used by AGIS with a " *
                "missing or non-finite value: $c")
            g = get!(index, id) do
                push!(ids, id)
                push!(groups, _DR4CCD[])
                length(ids)
            end
            push!(groups[g], c)
        end
    end
    isempty(ids) && error("reduce_dr4_transits: no CCD observation in the table was used by AGIS.")
    return ids, groups
end

# The location of a Student-t with `nu` degrees of freedom and squared scales
# `se² + s²` through `x`, its expected-information error, and the log of the
# likelihood integrated over the location (at its curvature).
function _dr4_t_location(x, se, s, nu)
    μ = Statistics.median(x)
    for _ in 1:100
        a = 0.0
        b = 0.0
        for k in eachindex(x)
            w = (nu + 1) / (nu * (se[k]^2 + s^2) + (x[k] - μ)^2)
            a += w * x[k]
            b += w
        end
        done = abs(a / b - μ) < 1e-8
        μ = a / b
        done && break
    end
    ll = 0.0
    info = 0.0
    for k in eachindex(x)
        v = se[k]^2 + s^2
        ll -= log(v) / 2 + (nu + 1) / 2 * log1p((x[k] - μ)^2 / (nu * v))
        info += (nu + 1) / (nu + 3) / v
    end
    return μ, 1 / sqrt(info), ll - log(info) / 2
end

# The star's extra per-CCD scale `s` [mas] at its maximum marginal likelihood.
# One or two CCDs say nothing useful about a scale; without a transit of three
# the formal errors stand alone.
function _dr4_ccd_scale(Z, SE, nu)
    multi = findall(z -> length(z) >= 3, Z)
    isempty(multi) && return 0.0
    f(s) = sum(j -> _dr4_t_location(Z[j], SE[j], s, nu)[3], multi)
    grid = vcat(0.0, exp.(range(log(0.005), log(2.0), length=40)))
    i = argmax(map(f, grid))
    fine = range(grid[max(i - 1, 1)], grid[min(i + 1, end)], length=21)
    return fine[argmax(map(f, fine))]
end

"""
One transit's information on its field of view's sinusoid coefficients
`c = (sine, cosine)`, from the differences between its CCDs.

Conditional on the Student-t weights `w` the model is Gaussian, so the
transit's CCDs split into its mean, which carries the abscissa, and the
deviations from it, which carry `c` alone. Returns the weighted mean phase
terms `S` (a change `δc` moves the abscissa by `-S ⋅ δc`) and the deviations'
score `g` and information `H` at `c`: their log-likelihood at `c + d` is
`g ⋅ d - d' H d / 2` up to a constant. `w` averages the complete-data
precision, so both carry the factor `(nu + 1)/(nu + 3)` that turns it into the
Student-t's expected information.
"""
function _dr4_within_info(x, se, P, c, s, nu)
    z = [x[k] - P[k] ⋅ c for k in eachindex(x)]
    μ, _, _ = _dr4_t_location(z, se, s, nu)
    w = [(nu + 1) / (nu * (se[k]^2 + s^2) + (z[k] - μ)^2) for k in eachindex(x)]
    W = sum(w)
    S = sum(w .* P) / W
    κ = (nu + 1) / (nu + 3)
    g = κ * sum(w[k] * (z[k] - μ) * (P[k] - S) for k in eachindex(x))
    H = κ * sum(w[k] * (P[k] - S) * (P[k] - S)' for k in eachindex(x))
    return S, g, H
end

"""
    reduce_dr4_transits(ccd; subpixel=true, nu=3) -> Table

Reduce the Gaia DR4 epoch astrometry of **one source** to one along-scan
abscissa per field-of-view transit, ready for [`GaiaDR4AstromObs`](@ref):

```julia
transits = reduce_dr4_transits(ccd)
obs = GaiaDR4AstromObs(transits; bp_rp=0.8, …)
```

The CCD observations AGIS used (`used_by_agis_al`) are collapsed to the
location of a Student-t distribution with `nu` degrees of freedom. Its squared
scale is `centroid_pos_error_al² + s²`, with one extra scatter `s` per star at
its maximum marginal likelihood. The location is as robust to a bad CCD as a
median, and ~10% less noisy at every magnitude.

With `subpixel=true` the star's along-scan **sub-pixel sinusoid** is fitted at
the same time, as a sine and a cosine of `2π sub_pixel_coord` in each field of
view, and removed from the abscissae. It matters for stars brighter than
G ≈ 6, whose saturated images AGIS's calibration does not describe, and is
consistent with zero for nearly all others; there is no magnitude switch. Its
four coefficients come only from the differences between the CCDs of a
transit, to which a companion contributes nothing, so the fit cannot absorb an
orbit.

# Input

Any Tables.jl table with the DR4 `epoch_astrometry` columns, in either form:

  * the archive's own: one row per transit, with arrays of 10 values (SM,
    AF1–AF9) in the per-CCD columns;
  * flattened: one row per CCD observation, rows of one transit sharing a
    `transit_id`.

It needs `transit_id`, `centroid_pos_al` and `centroid_pos_error_al` [mas],
`scan_pos_angle` [degrees], `parallax_factor_al`, `used_by_agis_al` (or an
`outlier_flag` that is 0 where it is true), `sub_pixel_coord` [pix] unless
`subpixel=false`, and the time as `epoch` [MJD] or `obs_time_tcb` (the
archive's ns since J2010.0, to which `obs_time_bary_corr` is added, or a JD).
`ra0`, `dec0` and `g_mag` are carried through when present. Transits with no
CCD used by AGIS are left out.

# Output

One row per transit, in time order, with `transit_id`, `epoch`,
`scan_pos_angle`, `parallax_factor_al`, `centroid_pos_al`,
`centroid_pos_error_al`, and

  * `fov`: 1 (preceding) or 2 (following);
  * `n_ccd`: the number of CCD observations used;
  * `ccd_scatter`: the star's extra per-CCD scatter `s` [mas];
  * `subpixel_sin_ref`, `subpixel_cos_ref`: the fitted coefficients [mas] of the
    transit's field of view. Their size says how much this term matters for
    your star;
  * seven more `subpixel_…` columns that let the likelihood marginalize those
    coefficients instead of trusting the fit.

The errors describe the scatter between CCDs. They do not include what all CCDs
of a transit share, such as the attitude error, so keep an `astrometric_jitter`
in the model.
"""
function reduce_dr4_transits(ccd; subpixel::Bool=true, nu::Real=3)
    nu > 0 || error("reduce_dr4_transits: `nu` must be positive; got $nu")
    cols = Tables.columns(ccd)
    names = Tables.columnnames(cols)
    ids, groups = _dr4_group_ccds(cols, names, subpixel)
    perm = sortperm([Statistics.mean(c.t for c in g) for g in groups])
    ids, groups = ids[perm], groups[perm]
    n = length(ids)
    fov = dr4_fov.(ids)
    X = [[c.x for c in g] for g in groups]
    SE = [[c.se for c in g] for g in groups]
    P = [[SVector(sincospi(2c.u)) for c in g] for g in groups]

    # The coefficients of each field of view, alternating with the scale.
    coef = [zero(SVector{2,Float64}) for _ in 1:2]
    resid(j) = [X[j][k] - P[j][k] ⋅ coef[fov[j]] for k in eachindex(X[j])]
    s = _dr4_ccd_scale(X, SE, nu)
    if subpixel
        for outer in 1:20
            s_old = s
            for _ in 1:100
                G = [-c / DR4_SUBPIXEL_PRIOR_SD^2 for c in coef]
                M = [SMatrix{2,2}(1.0I) / DR4_SUBPIXEL_PRIOR_SD^2 for _ in 1:2]
                for j in 1:n
                    _, g, H = _dr4_within_info(X[j], SE[j], P[j], coef[fov[j]], s, nu)
                    G[fov[j]] += g
                    M[fov[j]] += H
                end
                step = [M[f] \ G[f] for f in 1:2]
                coef = coef .+ step
                maximum(norm, step) < 1e-6 && break
            end
            s = _dr4_ccd_scale(map(resid, 1:n), SE, nu)
            abs(s - s_old) <= 1e-3 * max(s, 0.01) && break
        end
    end

    loc = [_dr4_t_location(resid(j), SE[j], s, nu) for j in 1:n]
    # Angles are averaged as differences from the first, so 359.999° and
    # 0.001° average to 0°.
    meanangle(g) = mod(g[1].ψ + Statistics.mean(rem(c.ψ - g[1].ψ, 360, RoundNearest) for c in g), 360)
    out = (; transit_id=ids,
        epoch=[Statistics.mean(c.t for c in g) for g in groups],
        scan_pos_angle=map(meanangle, groups),
        parallax_factor_al=[Statistics.mean(c.fal for c in g) for g in groups],
        centroid_pos_al=first.(loc),
        centroid_pos_error_al=getindex.(loc, 2),
        fov, n_ccd=length.(groups), ccd_scatter=fill(s, n))
    for nm in (:ra0, :dec0)
        nm in names || continue
        v = unique(skipmissing(Tables.getcolumn(cols, nm)))
        length(v) == 1 || error("reduce_dr4_transits: `$nm` is not constant; DR4 gives one " *
                                "tangent point per source.")
        out = merge(out, NamedTuple{(nm,)}((fill(Float64(v[1]), n),)))
    end
    if :g_mag in names
        g = filter(isfinite, map(_dr4_float, Tables.getcolumn(cols, :g_mag)))
        isempty(g) || (out = merge(out, (; g_mag=fill(Statistics.median(g), n))))
    end
    if subpixel
        info = [_dr4_within_info(X[j], SE[j], P[j], coef[fov[j]], s, nu) for j in 1:n]
        out = merge(out, NamedTuple{DR4_SUBPIXEL_COLS}((
            [q[1][1] for q in info], [q[1][2] for q in info],
            [coef[f][1] for f in fov], [coef[f][2] for f in fov],
            [q[2][1] for q in info], [q[2][2] for q in info],
            [q[3][1, 1] for q in info], [q[3][1, 2] for q in info], [q[3][2, 2] for q in info])))
    end
    return Table(out)
end
export reduce_dr4_transits

# The prior on the two field-of-view offsets as smooth functions of G and
# BP − RP: mean = S5 (m + k (bp_rp − 1)) + S3 m3 and sd = floor + t5 S5 + t3 S3,
# with the logistic steps S5 = 1/(1 + exp((G − G5)/w5)) and S3 likewise. Fitted
# to per-star offsets measured on 6,585 DR4 stars.
const _DR4_FOV_PRIOR = (
    common=(G5=5.67082, w5=0.332742, G3=3.13271, w3=0.183492, m=0.0123267, k=-0.033733,
        m3=-0.4511, floor=0.005, t5=0.0270105, t3=0.0812126),
    diff=(G5=5.14122, w5=0.436525, G3=2.65486, w3=0.113704, m=0.121449, k=-0.229361,
        m3=-0.830667, floor=0.0124867, t5=0.0837676, t3=0.0282722))

"""
    dr4_fov_offset_prior(G; bp_rp=nothing) -> (; common, diff)

Priors, as two `Normal` distributions [mas], on the along-scan offsets of
Gaia's two fields of view for a star of magnitude `G`: `common`, the offset
both share, and `diff`, following minus preceding. These are the defaults of
[`GaiaDR4AstromObs`](@ref)'s `fov_common_mas` and `fov_diff_mas`.

Bright stars carry offsets that the DR4 calibration leaves behind: the
difference scatters by ~0.2 mas at G ≈ 5 and depends on colour, and the common
part reaches −0.4 mas at G < 3. Fainter than G ≈ 7 both priors are 0.005–0.013
mas wide. Unmodelled, the difference reads as excess noise, and the common part
as a companion near one year, because Gaia scans at a fixed angle from the Sun.

Without `bp_rp` the mean is that of a star of `bp_rp = 0.8`, and the width
grows by what a colour scatter of 0.6 mag does to it. That matters for G ≲ 6.5
only.

The priors describe the core of the population. About 6% of the bright stars
they were fitted to, mostly with RUWE > 1.4, lie outside it. If a fit pushes an
offset against its prior, widen it in your own `variables` block.
"""
function dr4_fov_offset_prior(G::Real; bp_rp::Union{Nothing,Real}=nothing)
    isfinite(G) || error("dr4_fov_offset_prior: G must be finite; got $G")
    (bp_rp === nothing || isfinite(bp_rp)) ||
        error("dr4_fov_offset_prior: bp_rp must be finite or `nothing`; got $bp_rp")
    return map(_DR4_FOV_PRIOR) do p
        S5 = 1 / (1 + exp((G - p.G5) / p.w5))
        S3 = 1 / (1 + exp((G - p.G3) / p.w3))
        c = something(bp_rp, 0.8)
        sd = p.floor + p.t5 * S5 + p.t3 * S3
        Normal(S5 * (p.m + p.k * (c - 1)) + S3 * p.m3,
            bp_rp === nothing ? hypot(sd, 0.6 * p.k * S5) : sd)
    end
end
export dr4_fov_offset_prior
