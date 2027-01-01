# `reduce_dr4_transits` and the two bright-star calibration terms it feeds in
# `GaiaDR4AstromObs`: the field-of-view offsets and the sub-pixel sinusoid.
#
#   - The reduction recovers a simulated sinusoid, with honest errors, from
#     either form of the archive's table.
#   - In the Gaussian limit the reduced likelihood (abscissae plus the
#     within-transit term) equals the CCD-level likelihood up to a constant.
#   - The variables contract: defaults, hand-written blocks, flags.
#
# Offline and self-contained.

using Octofitter
using Octofitter.TypedTables: Table
using PlanetOrbits
using Distributions, LinearAlgebra, Random, Statistics, Test
using FiniteDiff

const DR4R_REF = 57936.375
const DR4R_COEF = ((0.35, -0.2), (-0.1, 0.4))   # (sine, cosine) per field of view

dr4r_transit_id(j, fov) = (Int64(j) << 17) | (Int64(fov - 1) << 15)

# A simulated star, as the archive publishes it: one row per transit, arrays of
# SM, AF1 … AF9, the SM never used. `truth` is what each transit's abscissa
# should come out as.
function dr4r_archive(rng; n=80, coef=DR4R_COEF, σ=0.15, noise=σ .* rand(rng, TDist(3), 10, n),
                      truth=randn(rng, n), se=0.1)
    fov = [1 + (j % 2) for j in 1:n]
    u = rand(rng, 10, n)
    x = [truth[j] + coef[fov[j]][1] * sinpi(2u[k, j]) + coef[fov[j]][2] * cospi(2u[k, j]) +
         noise[k, j] for k in 1:10, j in 1:n]
    x[1, :] .+= 50.0                                   # the SM is not astrometric
    t_ns = [round(Int64, (2000.0 + 20.0j) * 86_400e9 + 4.86e9k) for k in 1:10, j in 1:n]
    tab = Table(
        source_id=fill(Int64(1234), n),
        transit_id=[dr4r_transit_id(1000 + j, fov[j]) for j in 1:n],
        ra0=fill(120.0, n), dec0=fill(-30.0, n), g_mag=fill(5.0, n),
        obs_time_tcb=[t_ns[:, j] for j in 1:n],
        obs_time_bary_corr=fill(2.0e11, n),
        scan_pos_angle=[fill(mod(37.0j, 360.0), 10) for j in 1:n],
        parallax_factor_al=[0.7 * sin(0.3j) for j in 1:n],
        centroid_pos_al=[x[:, j] for j in 1:n],
        centroid_pos_error_al=[fill(se, 10) for _ in 1:n],
        sub_pixel_coord=[u[:, j] for j in 1:n],
        used_by_agis_al=[[false; trues(9)] for _ in 1:n])
    return (; tab, truth, fov)
end

# The same observations, one row per CCD.
function dr4r_flat(tab)
    per(col, k, j) = col[j] isa AbstractVector ? col[j][k] : col[j]
    idx = [(k, j) for j in eachindex(tab.transit_id) for k in 1:10]
    names = setdiff(propertynames(tab), (:obs_time_tcb, :obs_time_bary_corr))
    cols = NamedTuple{Tuple(names)}(Tuple([per(getproperty(tab, nm), k, j) for (k, j) in idx] for nm in names))
    epoch = [55197.0 + (tab.obs_time_tcb[j][k] + tab.obs_time_bary_corr[j]) / 86_400e9 for (k, j) in idx]
    return Table(merge(cols, (; epoch)))
end

dr4r_coefs(r) = [first(getproperty(r, c)[r.fov.==f]) for f in 1:2 for c in (:subpixel_sin_ref, :subpixel_cos_ref)]

@testset "the sinusoid and the abscissae are recovered" begin
    s = dr4r_archive(Xoshiro(1))
    r = reduce_dr4_transits(s.tab)
    @test length(r.epoch) == 80
    @test r.fov == s.fov
    @test all(==(9), r.n_ccd)
    @test r.ra0[1] == 120.0 && r.g_mag[1] == 5.0
    @test dr4r_coefs(r) ≈ [0.35, -0.2, -0.1, 0.4] atol = 0.06

    # It beats the transit median, and a collapse that ignores the sinusoid.
    err(y) = sqrt(mean(abs2, y .- s.truth))
    med = [median(v[2:10]) for v in s.tab.centroid_pos_al]
    plain = reduce_dr4_transits(s.tab; subpixel=false)
    @test !hasproperty(plain, :subpixel_sin)
    @test err(r.centroid_pos_al) < 0.75 * err(med)
    @test err(r.centroid_pos_al) < 0.75 * err(plain.centroid_pos_al)
    z = (r.centroid_pos_al .- s.truth) ./ r.centroid_pos_error_al
    @test 0.8 < std(z) < 1.2

    # Both forms of the table are the same data.
    f = reduce_dr4_transits(dr4r_flat(s.tab))
    for c in propertynames(r)
        @test getproperty(f, c) ≈ getproperty(r, c) rtol = 1e-9
    end
    # …in whatever order the rows come.
    g = reduce_dr4_transits(dr4r_flat(s.tab)[shuffle(Xoshiro(2), 1:800)])
    @test g.centroid_pos_al ≈ r.centroid_pos_al atol = 1e-6
end

@testset "a Student-t location" begin
    x = [0.1, -0.05, 0.02, 0.0, 0.03]
    se = [0.1, 0.2, 0.1, 0.3, 0.1]
    # Many degrees of freedom: the inverse-variance mean and its error.
    μ, e, _ = Octofitter._dr4_t_location(x, se, 0.05, 1e10)
    w = 1 ./ (se .^ 2 .+ 0.05^2)
    @test μ ≈ sum(w .* x) / sum(w) atol = 1e-8
    @test e ≈ 1 / sqrt(sum(w)) rtol = 1e-6
    # Three: one wild CCD hardly moves it.
    μ0, = Octofitter._dr4_t_location(x, se, 0.0, 3)
    μ1, = Octofitter._dr4_t_location([x; 30.0], [se; 0.1], 0.0, 3)
    @test abs(μ1 - μ0) < 0.05
    # One CCD is its own location.
    @test Octofitter._dr4_t_location([0.7], [0.1], 0.0, 3)[1] == 0.7
end

@testset "the coefficients' errors are calibrated" begin
    # (estimate − truth) whitened by the information the likelihood will use.
    z = Float64[]
    for seed in 1:60
        s = dr4r_archive(Xoshiro(100 + seed); n=40)
        r = reduce_dr4_transits(s.tab)
        t = GaiaDR4AstromObs(r; name="GaiaDR4").subpixel_terms
        append!(z, cholesky(Symmetric(Matrix(t.info))).U * (collect(t.ref) .- [0.35, -0.2, -0.1, 0.4]))
    end
    @info "sub-pixel coefficients: rms of (estimate - truth)/error" rms = sqrt(mean(abs2, z))
    @test 0.85 < sqrt(mean(abs2, z)) < 1.2
end

# θ_obs and the abscissae of a single star that does not move: what is left is
# the calibration terms alone.
function dr4r_calibration(obs, θ)
    w = zeros(promote_type(Float64, map(typeof, values(θ))...), length(obs.table.epoch))
    return Octofitter._dr4_add_calibration!(w, obs, θ)
end

@testset "Gaussian limit: the reduction loses nothing" begin
    rng = Xoshiro(5)
    n = 30
    s = dr4r_archive(rng; n, noise=0.2 .* randn(rng, 10, n))
    r = reduce_dr4_transits(s.tab; nu=1e9)
    obs = GaiaDR4AstromObs(r; name="GaiaDR4")
    v = 0.1^2 + r.ccd_scatter[1]^2
    # log-likelihood of transit positions `m`, offsets and coefficients `c`
    function ccd_level(m, c)
        ll = 0.0
        for j in 1:n, k in 2:10
            f = s.fov[j]
            u = s.tab.sub_pixel_coord[j][k]
            ll -= (s.tab.centroid_pos_al[j][k] - m[j] - c[2*f-1] * sinpi(2u) - c[2*f] * cospi(2u))^2 / 2v
        end
        return ll
    end
    function reduced(m, c)
        θ = NamedTuple{Octofitter.DR4_SUBPIXEL_VARS}(Tuple(c))
        w = m .+ dr4r_calibration(obs, θ)
        return -sum(abs2, (r.centroid_pos_al .- w) ./ r.centroid_pos_error_al) / 2 +
               Octofitter._dr4_subpixel_ln_like(obs, θ, Float64)
    end
    diffs = map(1:20) do _
        m = s.truth .+ 0.1 .* randn(rng, n)
        c = [0.35, -0.2, -0.1, 0.4] .+ 0.2 .* randn(rng, 4)
        ccd_level(m, c) - reduced(m, c)
    end
    @test maximum(diffs) - minimum(diffs) < 1e-4
end

dr4r_star() = Octofitter.Body(name="A", variables=@variables begin
    mass = 1.0
    flux = 1.0
end)

function dr4r_absolute_system(obs)
    return Octofitter.System(name="calib", bodies=[dr4r_star()], observations=[obs],
        variables=@variables begin
            plx ~ Uniform(10, 30)
            dra ~ Normal(0, 10)
            ddec ~ Normal(0, 10)
            ra = 120.0 + dra / (3.6e6 * cosd(-30.0))
            dec = -30.0 + ddec / 3.6e6
            pmra ~ Normal(0, 50)
            pmdec ~ Normal(0, 50)
            rv = 0.0
            ref_epoch = $DR4R_REF
        end)
end

@testset "default variables, flags and their errors" begin
    r = reduce_dr4_transits(dr4r_archive(Xoshiro(1)).tab)
    plain = reduce_dr4_transits(dr4r_archive(Xoshiro(1)).tab; subpixel=false)
    vars(o) = Set(keys(o.priors.priors))
    sub = Set(Octofitter.DR4_SUBPIXEL_VARS)
    off = Set(Octofitter.DR4_FOV_VARS)

    # On by default for a reduced table, with the variables they need.
    obs = GaiaDR4AstromObs(r; bp_rp=0.3)
    @test obs.subpixel && obs.fov_offsets
    @test vars(obs) == union(sub, off, [:astrometric_jitter])
    p = dr4_fov_offset_prior(5.0; bp_rp=0.3)
    @test obs.priors.priors[:fov_diff_mas] == p.diff
    @test GaiaDR4AstromObs(r; G=9.0).priors.priors[:fov_common_mas] == dr4_fov_offset_prior(9.0).common
    # Each switches off on its own.
    @test vars(GaiaDR4AstromObs(r; subpixel=false)) == union(off, [:astrometric_jitter])
    @test vars(GaiaDR4AstromObs(r; fov_offsets=false)) == union(sub, [:astrometric_jitter])
    @test vars(GaiaDR4AstromObs(plain)) == union(off, [:astrometric_jitter])
    # A table without the columns is fitted as it always was: no new terms, no
    # default variables.
    bare = Table(; r.epoch, r.scan_pos_angle, r.parallax_factor_al, r.centroid_pos_al, r.centroid_pos_error_al)
    b = GaiaDR4AstromObs(bare)
    @test !b.subpixel && !b.fov_offsets && isempty(vars(b))
    @test_throws "needs a `fov` column" GaiaDR4AstromObs(bare; fov_offsets=true)
    @test_throws "reduce_dr4_transits" GaiaDR4AstromObs(bare; subpixel=true)
    @test_throws "Pass `G=`" GaiaDR4AstromObs(Table(bare; r.fov))

    # A hand-written block must declare what is on, and nothing that is off.
    jitter = @variables begin
        astrometric_jitter ~ LogUniform(1e-4, 10)
    end
    offsets = @variables begin
        fov_common_mas ~ p.common
        fov_diff_mas ~ p.diff
    end
    sinusoid = @variables begin
        subpixel_sin_fov1 ~ Normal(0, 1)
        subpixel_cos_fov1 ~ Normal(0, 1)
        subpixel_sin_fov2 ~ Normal(0, 1)
        subpixel_cos_fov2 = 0.4
    end
    @test_throws "fov_common_mas" GaiaDR4AstromObs(r; variables=jitter)
    @test_throws "subpixel_cos_fov2 ~ Normal(0, 1)" GaiaDR4AstromObs(r; variables=vcat(jitter, offsets))
    @test GaiaDR4AstromObs(r; variables=vcat(jitter, offsets, sinusoid)).subpixel
    @test !GaiaDR4AstromObs(r; variables=jitter, subpixel=false, fov_offsets=false).subpixel
    @test_throws "nothing would read them" GaiaDR4AstromObs(r; variables=vcat(jitter, offsets, sinusoid), subpixel=false)
    @test_throws "nothing would read them" GaiaDR4AstromObs(bare; variables=offsets)

    # Per-CCD tables are sent to the reduction.
    tab = dr4r_archive(Xoshiro(1)).tab
    arch = Table(tab; epoch=first.(tab.obs_time_tcb) ./ 86_400e9)
    @test_throws "reduce_dr4_transits" GaiaDR4AstromObs(arch)
    @test_logs (:warn, r"repeats `transit_id`s") match_mode = :any GaiaDR4AstromObs(dr4r_flat(tab))
end

@testset "malformed CCD tables" begin
    tab = dr4r_archive(Xoshiro(1); n=20).tab
    drop(nm) = Table(Base.structdiff(Octofitter.TypedTables.columns(tab), NamedTuple{(nm,)}))
    @test_throws "subpixel=false" reduce_dr4_transits(drop(:sub_pixel_coord))
    @test length(reduce_dr4_transits(drop(:sub_pixel_coord); subpixel=false)) == 20
    @test_throws "used_by_agis_al" reduce_dr4_transits(drop(:used_by_agis_al))
    @test_throws "more than one `source_id`" reduce_dr4_transits(Table(tab; source_id=1:20))
    # A transit no CCD of which was used is left out, whatever else it lacks.
    used = deepcopy(tab.used_by_agis_al)
    used[3] .= false
    x = Vector{Union{Missing,Vector{Float64}}}(tab.centroid_pos_al)
    x[3] = missing
    r = reduce_dr4_transits(Table(tab; used_by_agis_al=used, centroid_pos_al=x))
    @test length(r) == 19
    @test !(tab.transit_id[3] in r.transit_id)
    # A used CCD must have a value.
    x2 = deepcopy(tab.centroid_pos_al)
    x2[4][5] = NaN
    @test_throws "non-finite" reduce_dr4_transits(Table(tab; centroid_pos_al=x2))
    # Scan angles either side of north average to north.
    ψ = [[359.999, 359.999, 0.001, 0.001, 359.999, 0.001, 359.999, 0.001, 0.0, 0.0] for _ in 1:20]
    @test all(a -> min(a, 360 - a) < 1e-3, reduce_dr4_transits(Table(tab; scan_pos_angle=ψ)).scan_pos_angle)
end

@testset "the terms reach the likelihood" begin
    r = reduce_dr4_transits(dr4r_archive(Xoshiro(3)).tab)
    obs = GaiaDR4AstromObs(r; name="GaiaDR4", bp_rp=0.8)
    # The offsets are common ± half the difference; the sinusoid is measured from
    # the coefficients already removed.
    ref = NamedTuple{Octofitter.DR4_SUBPIXEL_VARS}(Tuple(obs.subpixel_terms.ref))
    w = dr4r_calibration(obs, merge(ref, (fov_common_mas=0.1, fov_diff_mas=0.3)))
    @test w ≈ [f == 2 ? 0.25 : -0.05 for f in r.fov]
    w = dr4r_calibration(obs, merge(ref, (subpixel_sin_fov2=ref.subpixel_sin_fov2 + 1,)))
    @test w ≈ [f == 2 ? s : 0.0 for (f, s) in zip(r.fov, r.subpixel_sin)]

    # Through a model: finite, and its gradient agrees with finite differences.
    # Data simulated at the point tested keep the log-density small enough for
    # finite differences to resolve.
    sys = dr4r_absolute_system(obs)
    model = Octofitter.LogDensityModel(sys; verbosity=0)
    θ0 = model.sample_priors(Xoshiro(4))
    Random.seed!(1)
    sim = Octofitter.generate_from_params(sys, model.arr2nt(θ0); add_noise=true)
    model = Octofitter.LogDensityModel(sim; verbosity=0)
    θ = model.link(θ0)
    ll, g = model.∇ℓπcallback(θ)
    @test isfinite(ll)
    g_fd = FiniteDiff.finite_difference_gradient(model.ℓπcallback, θ, Val(:central); relstep=1e-5, absstep=1e-4)
    @test g ≈ g_fd rtol = 1e-4
end

@testset "simulated data and epoch subsets keep both terms" begin
    r = reduce_dr4_transits(dr4r_archive(Xoshiro(3)).tab)
    sys = dr4r_absolute_system(GaiaDR4AstromObs(r; name="GaiaDR4", bp_rp=0.8))
    nt = Octofitter.drawfrompriors(sys)
    sim = only(Octofitter.generate_from_params(sys, nt; add_noise=false).observations)
    @test sim.subpixel && sim.fov_offsets
    # Noiseless data put the within-transit maximum at the coefficients they were
    # made with.
    t = sim.subpixel_terms
    θ = nt.observations.GaiaDR4
    @test t.ref + t.info \ t.score ≈ collect(values(θ[Octofitter.DR4_SUBPIXEL_VARS])) rtol = 1e-6
    noisy = only(Octofitter.generate_from_params(sys, nt; add_noise=true).observations)
    @test noisy.subpixel_terms.score != t.score

    # A subset carries its own transits' information only.
    a = Octofitter.likeobj_from_epoch_subset(sim, 1:30)
    b = Octofitter.likeobj_from_epoch_subset(sim, 31:80)
    @test a.subpixel_terms.info + b.subpixel_terms.info ≈ t.info
    @test a.subpixel_terms.score + b.subpixel_terms.score ≈ t.score
end

@testset "obs_time_tcb: nanoseconds or Julian dates, integer or float" begin
    t_ns = round(Int64, 2500.25 * 86_400e9)
    @test Octofitter._dr4_time_mjd(t_ns) ≈ 57697.25 atol = 1e-9
    @test Octofitter._dr4_time_mjd(Float64(t_ns)) ≈ 57697.25 atol = 1e-9
    @test Octofitter._dr4_time_mjd(t_ns, 86_400e9) ≈ 57698.25 atol = 1e-9
    @test Octofitter._dr4_time_mjd(2_457_697.75) ≈ 57697.25 atol = 1e-9
    @test isnan(Octofitter._dr4_time_mjd(missing))
    @test_throws "neither nanoseconds" Octofitter._dr4_time_mjd(57697.25)

    # A reader that made the archive's integers floats gets the same epochs.
    tab = dr4r_archive(Xoshiro(1); n=20).tab
    r = reduce_dr4_transits(tab)
    rf = reduce_dr4_transits(Table(tab; obs_time_tcb=[Float64.(t) for t in tab.obs_time_tcb]))
    @test rf.epoch ≈ r.epoch atol = 1e-8
    @test all(t -> 55000 < t < 60000, r.epoch)

    # A per-transit table that still has the archive's times and no `epoch`.
    bare = Table(; r.scan_pos_angle, r.parallax_factor_al, r.centroid_pos_al, r.centroid_pos_error_al,
        outlier_flag=falses(length(r)))
    ns = round.(Int64, (r.epoch .- 55197.0) .* 86_400e9)
    build(t) = GaiaDR4AstromObs(t; fov_offsets=false, subpixel=false)
    want = build(Table(bare; r.epoch)).table.epoch
    @test build(Table(bare; obs_time_tcb=ns)).table.epoch ≈ want atol = 1e-8
    @test build(Table(bare; obs_time_tcb=ns .- 1000, obs_time_bary_corr=fill(1000, length(r)))).table.epoch ≈ want atol = 1e-8
    @test build(Table(bare; obs_time_tcb=r.epoch .+ 2_400_000.5)).table.epoch ≈ want atol = 1e-8
end
