# `TychoLegacyObs` — Legacy-catalogue Tycho-2 observed positions, Recipe B,
# forward-modelled with the Tycho-2 scan design (tycho2_scan_design/v1).
#
# The catalogue parquets are not available offline. The scan-design reference
# vectors (`test/tycho2-scan-test-vectors.json`, copied from the design
# product: HIP 104214 = 61 Cyg A, HIP 91772, HIP 63721 with their own
# Hipparcos scan records, TYC 1287-1724-1 from the scan law) and the scan-law
# table (`test/tycho2-scan-orbits.feather`, = orbits.parquet) are; the
# tycho2.parquet row is synthesised with the dr4/v0.3.1 columns.

using Octofitter
using Octofitter: Octofitter, TychoLegacyObs, legacy_early_epoch_obs, tycho_scan_passes
using PlanetOrbits
using Distributions, LinearAlgebra, Random, Statistics, Test
using FiniteDiff
using JSON

const TL_J1991 = Octofitter.hipparcos_catalog_epoch_mjd
const TL_PLX = 25.0     # mas, the "Gaia" parallax of the synthetic star
const TL_VEC = JSON.parsefile(joinpath(@__DIR__, "..", "tycho2-scan-test-vectors.json"))
const TL_ORBITS = Octofitter.Arrow.Table(joinpath(@__DIR__, "..", "tycho2-scan-orbits.feather"))
tl_vec(id) = TL_VEC[findfirst(v -> v["id"] == id, TL_VEC)]
const TL_61CYG = tl_vec("104214")
const TL_TYCONLY = tl_vec("1287-1724-1")

tl_mat(a) = [Float64(a[i][j]) for i in 1:2, j in 1:2]

"The reference vector's transit table, in the columns of hip_transits.parquet."
function tl_transits(v)
    t = v["transits"]
    ea = t["earth_au"]
    return (; epoch=Float64.(t["epoch_from_J1991_25"]), cpsi=Float64.(t["cpsi"]),
        spsi=Float64.(t["spsi"]), n_transits=Float64.(t["w"]),
        earth_x=[Float64(e[1]) for e in ea], earth_y=[Float64(e[2]) for e in ea],
        earth_z=[Float64(e[3]) for e in ea])
end

"A tycho2_design.parquet row for reference vector `v` (its E and b);
const = −plx_removed b + (T − E) μ_ap."
function tl_design(v; tyc=v["tyc"], plx_removed=0.0, pm_ap=(0.0, 0.0))
    E = tl_mat(v["E"]); b = Float64.(v["b"])
    T = [v["epoch_ra"] 0.0; 0.0 v["epoch_dec"]]
    c = -plx_removed .* b .+ (T .- E) * collect(pm_ap)
    return (; tyc, design_source=v["source"], E_aa=E[1, 1], E_ad=E[1, 2], E_da=E[2, 1],
        E_dd=E[2, 2], b_ra=b[1], b_dec=b[2], plx_removed, pm_ap_ra=pm_ap[1],
        pm_ap_dec=pm_ap[2], const_ra=c[1], const_dec=c[2])
end

"A synthetic dr4/v0.3.1 `tycho2.parquet` row at reference vector `v`'s position."
function tl_row(v=TL_61CYG; overrides...)
    ϖG = TL_PLX
    Q = (0.004, 1e-4, 0.0025)
    σ0a, σ0d = 9.0, 7.0                      # without the catalogue's leak variance
    sa = sqrt(σ0a^2 + ϖG^2 * Q[1]); sd = sqrt(σ0d^2 + ϖG^2 * Q[3])
    ρ = (-0.2 * σ0a * σ0d + ϖG^2 * Q[2]) / (sa * sd)
    row = (; tyc=v["tyc"], hip=missing, ra_obs=v["ra_deg"], dec_obs=v["dec_deg"],
        epoch_ra=v["epoch_ra"], epoch_dec=v["epoch_dec"],
        sigma_ra=sa, sigma_dec=sd, corr_radec=ρ,
        frame_dra=1.1, frame_ddec=-0.6,
        frame_var_aa=0.05, frame_var_ad=0.004, frame_var_dd=0.04,
        plx_leak_ra=0.15, plx_leak_dec=-0.08,      # not used by the scan-design model
        plx_leak_q_aa=Q[1], plx_leak_q_ad=Q[2], plx_leak_q_dd=Q[3],
        plx_gaia=ϖG, pos_flag=" ", flags=0)
    return merge(row, NamedTuple(overrides))
end

tl_obs(v=TL_61CYG; design_kw=(;), kw...) =
    TychoLegacyObs(tl_row(v); design=tl_design(v; design_kw...), transits=tl_transits(v),
        target=:A, kw...)

"An absolute-frame system at (ra, dec) + offsets at J1991.25."
function tl_system(obs_list; v=TL_61CYG, ra=v["ra_deg"], dec=v["dec_deg"], dra=0.0, ddec=0.0,
                   plx=TL_PLX, pmra=12.0, pmdec=-30.0, rv=0.0, companion=nothing, free=false)
    A = Octofitter.Body(name="A", variables=@variables begin
        mass = 1.0
    end)
    bodies = isnothing(companion) ? [A] :
        [A, Octofitter.Body(name="b", about=A, variables=companion)]
    plx0 = plx
    ra_f = ra + dra / (3.6e6 * cosd(dec)); dec_f = dec + ddec / 3.6e6
    vars = free ? (@variables begin
            Δra_mas ~ Normal(0, 10)
            plx ~ truncated(Normal(plx0, 1.0), lower=1.0)
            ra = $ra_f + Δra_mas / (3.6e6 * cosd($dec_f))
            dec = $dec_f
            pmra = $pmra
            pmdec = $pmdec
            rv = $rv
            ref_epoch = $TL_J1991
        end) : (@variables begin
            ra = $ra_f
            dec = $dec_f
            plx = $plx
            pmra = $pmra
            pmdec = $pmdec
            rv = $rv
            ref_epoch = $TL_J1991
        end)
    return Octofitter.System(name="tl", bodies=bodies, observations=obs_list,
        variables=vars, observing_geometry=false)
end

function tl_ctx(sys, obs, θ=Float64[])
    nt = Octofitter.make_arr2nt(sys)(θ)
    lnl = Octofitter.make_ln_like(sys, nt)
    posys = lnl.build(nt)
    eps, maps = Octofitter.epoch_plan(sys)
    traj = orbitsolve(posys, eps; method=sys.method,
        observing_geometry=sys.observing_geometry,
        barycentric_lighttime=sys.barycentric_lighttime)
    key = Symbol(Octofitter.normalizename(Octofitter.likelihoodname(obs)))
    θ_obs = hasproperty(nt.observations, key) ? getproperty(nt.observations, key) : (;)
    return Octofitter.ObsContext(nt, θ_obs, posys, traj, maps[obs])
end
tl_sim(sys, obs, θ=Float64[]) = Octofitter.simulate(obs, tl_ctx(sys, obs, θ))
tl_ll(sys, obs, θ=Float64[]) = Octofitter.ln_like(obs, tl_ctx(sys, obs, θ))

"The reference test path (r_testvec.py): proper motion (100, −50) mas/yr from
J1991.25, parallax 50 mas, circular orbit P = 5 yr radii (3, 2) mas."
function tl_testpath(t, P)
    lin = [100 * (t - 1991.25), -50 * (t - 1991.25)] .+ 50 .* P
    return lin .+ [3cos(2π * (t - 1991) / 5), 2sin(2π * (t - 1991) / 5)]
end

@testset "scan design: estimator matches the numpy reference" begin
    for v in TL_VEC
        tr = tl_transits(v)
        W, N = Octofitter._tycscan_weights(tr.cpsi, tr.spsi, tr.n_transits; r=v["r"])
        @test Matrix(sum(W)) ≈ [1.0 0.0; 0.0 1.0] atol = 1e-12
        @test Matrix(N) ≈ tl_mat(v["N"]) rtol = 1e-12
        for k in 1:3
            @test Matrix(W[k]) ≈ tl_mat(v["W_first3"][k]) rtol = 1e-10 atol = 1e-14
        end
        P = [collect(Octofitter._tycscan_parallax(v["ra_deg"], v["dec_deg"],
            tr.earth_x[k], tr.earth_y[k], tr.earth_z[k])) for k in eachindex(W)]
        t = tr.epoch .+ 1991.25
        E = sum(W[k] * t[k] for k in eachindex(W))
        b = sum(W[k] * P[k] for k in eachindex(W))
        @test Matrix(E) ≈ tl_mat(v["E"]) rtol = 1e-12 atol = 1e-10
        @test b ≈ Float64.(v["b"]) atol = 1e-12
        pred = sum(W[k] * tl_testpath(t[k], P[k]) for k in eachindex(W))
        @test pred ≈ Float64.(v["prediction_mas"]) atol = 1e-9
        # the observation stores the same design
        obs = tl_obs(v)
        @test Matrix(obs.E) ≈ tl_mat(v["E"]) atol = 1e-10
        @test obs.b ≈ Float64.(v["b"]) atol = 1e-12
        @test Matrix(obs.W[1]) ≈ tl_mat(v["W_first3"][1]) rtol = 1e-10 atol = 1e-14
        @test Octofitter.epochs(obs) ≈ TL_J1991 .+ tr.epoch .* 365.25
        @test obs.design_source == v["source"]
    end
end

@testset "scan design: tycho_scan_passes reproduces the generator" begin
    v = TL_TYCONLY
    @test v["source"] == "scan_law"
    p = tycho_scan_passes(v["ra_deg"], v["dec_deg"], TL_ORBITS)
    tr = tl_transits(v)
    @test p.epoch == tr.epoch
    @test p.cpsi ≈ tr.cpsi atol = 1e-12
    @test p.spsi ≈ tr.spsi atol = 1e-12
    @test p.w ≈ tr.n_transits rtol = 1e-10
    @test [p.earth_x p.earth_y p.earth_z] ≈ [tr.earth_x tr.earth_y tr.earth_z] atol = 1e-12
    # the generator's output is directly a transit table (`w` column)
    obs = TychoLegacyObs(tl_row(v); design=tl_design(v), transits=p, target=:A)
    @test obs.b ≈ Float64.(v["b"]) atol = 1e-10
    # for a Hipparcos star the scan law approximates its own records
    # (SPEC: rms 0.06 yr in E)
    c = TL_61CYG
    pc = tycho_scan_passes(c["ra_deg"], c["dec_deg"], TL_ORBITS)
    Wg, _ = Octofitter._tycscan_weights(pc.cpsi, pc.spsi, pc.w)
    Eg = sum(Wg[k] * (pc.epoch[k] + 1991.25) for k in eachindex(Wg))
    @test maximum(abs, diag(Eg) .- diag(tl_mat(c["E"]))) < 0.25
end

@testset "datum, covariance, flags" begin
    row = tl_row()
    obs = tl_obs()
    @test obs.y == (-row.frame_dra, -row.frame_ddec)
    C = [row.sigma_ra^2 row.corr_radec*row.sigma_ra*row.sigma_dec;
         row.corr_radec*row.sigma_ra*row.sigma_dec row.sigma_dec^2] .+
        [row.frame_var_aa row.frame_var_ad; row.frame_var_ad row.frame_var_dd]
    Qc = [row.plx_leak_q_aa row.plx_leak_q_ad; row.plx_leak_q_ad row.plx_leak_q_dd]
    Qb = [2.5e-3 6e-5; 6e-5 8.3e-4]
    @test obs.plx_gaia == TL_PLX
    # Σ(ϖ) = C − ϖ_G² Q_cat + (ϖ − plx_removed)² Q_b
    @test collect(Octofitter._tycleg_cov(obs, 40.0)) ≈ (C .- TL_PLX^2 .* Qc .+ 40.0^2 .* Qb)[[1, 3, 4]]
    oh = tl_obs(; design_kw=(; plx_removed=38.0))
    @test collect(Octofitter._tycleg_cov(oh, 40.0)) ≈ (C .- TL_PLX^2 .* Qc .+ 2.0^2 .* Qb)[[1, 3, 4]]
    # NaN plx_gaia (no counterpart parallax): the catalogue used 0
    on = TychoLegacyObs(tl_row(; plx_gaia=NaN); design=tl_design(TL_61CYG),
        transits=tl_transits(TL_61CYG), target=:A)
    @test on.plx_gaia == 0.0
    # v0.3 rows (no plx_gaia) are refused
    r03 = Base.structdiff(row, NamedTuple{(:plx_gaia,)})
    @test_throws ErrorException TychoLegacyObs(r03; design=tl_design(TL_61CYG),
        transits=tl_transits(TL_61CYG), target=:A)
    # flag 32: no datum; flag 16: warning
    @test_throws ErrorException TychoLegacyObs(tl_row(; flags=32 | 1); design=tl_design(TL_61CYG),
        transits=tl_transits(TL_61CYG), target=:A)
    @test_logs (:warn, r"flag 16") TychoLegacyObs(tl_row(; flags=16); design=tl_design(TL_61CYG),
        transits=tl_transits(TL_61CYG), target=:A)
    # design for another entry, or a transit table that does not reproduce it
    @test_throws ErrorException TychoLegacyObs(row; design=tl_design(TL_61CYG; tyc="1-2-1"),
        transits=tl_transits(TL_61CYG), target=:A)
    tr = tl_transits(TL_61CYG)
    short = map(c -> c[2:end], tr)
    @test_throws ErrorException TychoLegacyObs(row; design=tl_design(TL_61CYG),
        transits=short, target=:A)
    @test_throws ErrorException TychoLegacyObs(row; design=tl_design(TL_61CYG),
        transits=tl_transits(tl_vec("91772")), target=:A)
    @test_throws ErrorException tl_obs(; blend_response=:foo)
end

@testset "requires an absolute frame and ref=Barycentre" begin
    obs = tl_obs()
    A = Octofitter.Body(name="A", variables=@variables begin mass = 1.0 end)
    @test_throws Exception Octofitter.System(name="bad", bodies=[A], observations=[obs],
        variables=(@variables begin plx = 10.0 end))
    obsr = tl_obs(; ref=:A)
    @test_throws Exception tl_system([obsr])
end

@testset "model = Σ_k W_k path(t_k) + const" begin
    for v in TL_VEC
        # The reference test path without its orbit, as a system; the datum
        # origin is the star's J1991.25 position.
        obs = TychoLegacyObs(tl_row(v; frame_dra=0.0, frame_ddec=0.0); design=tl_design(v),
            transits=tl_transits(v), target=:A)
        sys = tl_system([obs]; v, plx=50.0, pmra=100.0, pmdec=-50.0)
        m = tl_sim(sys, obs).model
        tr = tl_transits(v)
        W, _ = Octofitter._tycscan_weights(tr.cpsi, tr.spsi, tr.n_transits)
        t = tr.epoch .+ 1991.25
        orb = sum(W[k] * [3cos(2π * (t[k] - 1991) / 5), 2sin(2π * (t[k] - 1991) / 5)] for k in eachindex(W))
        @test m ≈ Float64.(v["prediction_mas"]) .- orb atol = 1e-6
        # the parallax enters as ϖ b: no plx_leak column is used
        m2 = tl_sim(tl_system([obs]; v, plx=57.0, pmra=100.0, pmdec=-50.0), obs).model
        # (to ~1e-8 mas: the system's distance enters the 3-D propagation)
        @test m2 .- m ≈ 7.0 .* Float64.(v["b"]) atol = 1e-6
        # const = −plx_removed b + (T − E) μ_ap adds straight through
        d = tl_design(v; plx_removed=49.0, pm_ap=(97.0, -52.0))
        oc = TychoLegacyObs(tl_row(v; frame_dra=0.0, frame_ddec=0.0); design=d,
            transits=tl_transits(v), target=:A)
        mc = tl_sim(tl_system([oc]; v, plx=50.0, pmra=100.0, pmdec=-50.0), oc).model
        E = tl_mat(v["E"]); T = [v["epoch_ra"] 0; 0 v["epoch_dec"]]
        @test mc .- m ≈ -49.0 .* Float64.(v["b"]) .+ (T .- E) * [97.0, -52.0] atol = 1e-8
        # with the right μ_ap and plx_removed, the datum is the path at the
        # published epochs plus the unremoved parallax (ϖ − plx_removed) b
        pub = [100 * (v["epoch_ra"] - 1991.25), -50 * (v["epoch_dec"] - 1991.25)]
        dd = tl_design(v; plx_removed=50.0, pm_ap=(100.0, -50.0))
        od = TychoLegacyObs(tl_row(v; frame_dra=0.0, frame_ddec=0.0); design=dd,
            transits=tl_transits(v), target=:A)
        md = tl_sim(tl_system([od]; v, plx=50.0, pmra=100.0, pmdec=-50.0), od).model
        @test md ≈ pub atol = 1e-6
    end
end

@testset "zero-residual row: ℓ at its maximum, displacement maps through" begin
    o0 = tl_obs()
    m = tl_sim(tl_system([o0]), o0).model
    row = tl_row(; frame_dra=-m[1], frame_ddec=-m[2])
    obs = TychoLegacyObs(row; design=tl_design(TL_61CYG), transits=tl_transits(TL_61CYG), target=:A)
    sys = tl_system([obs])
    s = tl_sim(sys, obs)
    @test maximum(abs, s.resid) < 1e-8
    dra, ddec = 4.0, -2.5
    sd = tl_sim(tl_system([obs]; dra, ddec), obs)
    @test sd.resid[1] ≈ -dra atol = 1e-3
    @test sd.resid[2] ≈ -ddec atol = 1e-3
    @test tl_ll(tl_system([obs]; dra, ddec), obs) < tl_ll(sys, obs)
    a, b, d = Octofitter._tycleg_cov(obs, TL_PLX)
    @test tl_ll(sys, obs) ≈ -log(2π) - log(a * d - b^2) / 2
    # generate_from_params without noise reproduces the model
    g = Octofitter.generate_from_params(obs, tl_ctx(sys, obs); add_noise=false)
    @test collect(g.y) ≈ s.model
end

@testset "orbit smearing: design vs instant evaluation" begin
    # Face-on circular orbits: the reflex has a constant amplitude A, so the
    # instantaneous model has |δx| = A and the design averages it over the
    # transits; for a W-weighted epoch spread σ_t the expected response is
    # ≈ |Σ_k w̄_k exp(iωt_k)| ≈ exp(−ω²σ_t²/2) of A.
    v = TL_61CYG
    tr = tl_transits(v)
    W, _ = Octofitter._tycscan_weights(tr.cpsi, tr.spsi, tr.n_transits)
    t = tr.epoch .+ 1991.25
    wbar = [LinearAlgebra.tr(Wk) / 2 for Wk in W]
    obs = tl_obs(v)
    s0 = tl_sim(tl_system([obs]), obs)
    for (P, lo, hi) in ((6.0, 0.55, 0.85), (15.0, 0.9, 0.99))
        a = cbrt(1.01 * P^2)
        comp = @variables begin
            mass = 0.01; M = 1.01
            a = $a; e = 0.0; i = 0.0; ω = 0.0; Ω = 0.0; tp = 48000.0
        end
        sysc = tl_system([obs]; companion=comp)
        ctx = tl_ctx(sysc, obs)
        tA = Octofitter.ref(ctx, Octofitter.refspec(:A))
        bc = Octofitter.ref(ctx, Octofitter.refspec(Octofitter.Barycentre))
        δ = [[raoff(Octofitter.solutionat(ctx, k), tA, bc), decoff(Octofitter.solutionat(ctx, k), tA, bc)]
             for k in eachindex(W)]
        A = norm(δ[1])
        @test all(d -> isapprox(norm(d), A; rtol=1e-6), δ)
        D = tl_sim(sysc, obs).model .- s0.model
        # the design response is Σ_k W_k δx(t_k)
        @test D ≈ sum(W[k] * δ[k] for k in eachindex(W)) rtol = 1e-6
        ratio = norm(D) / A
        ω = 2π / P
        χ = abs(sum(wbar[k] * cis(ω * t[k]) for k in eachindex(t)))
        @test lo < ratio < hi
        # (scalar approximation of the 2×2 W_k: good to ~0.05)
        @test ratio ≈ χ atol = 0.07
        # instant evaluation at the published epochs (what the model used to do)
        sol_at(ep) = orbitsolve(ctx.system, Octofitter._tycleg_jyear2mjd(ep))
        inst = [raoff(sol_at(v["epoch_ra"]), tA, bc), decoff(sol_at(v["epoch_dec"]), tA, bc)]
        @test norm(inst) ≈ A rtol = 0.05
        err = norm(D .- inst) / A
        @info "Tycho-2 smearing, 61 Cyg A design" P ratio χ err
        P == 6.0 ? (@test err > 0.25) : (@test 0.05 < err < 0.4)
    end
end

@testset "blend response table" begin
    β = Octofitter._tyc_blend_beta
    @test β(0.1, false) == 1.0
    @test β(3.0, false) == 0.0
    @test β(0.375, false) ≈ 0.84
    @test β(0.7, true) ≈ 0.66
    @test β(0.6125, false) ≈ (0.75 + 0.44) / 2
end

@testset "gradients" begin
    for v in (TL_61CYG, TL_TYCONLY)
        o0 = tl_obs(v)
        m = tl_sim(tl_system([o0]; v), o0).model
        obs = TychoLegacyObs(tl_row(v; frame_dra=-m[1], frame_ddec=-m[2]);
            design=tl_design(v; plx_removed=20.0), transits=tl_transits(v), target=:A)
        comp = @variables begin
            mass ~ Uniform(0.001, 0.05); M = 1.01
            a = 5.0; e = 0.2; i = 0.9; ω = 1.0; Ω = 2.0; tp = 48000.0
        end
        sys = tl_system([obs]; v, companion=comp, free=true, rv=-30e3)
        model = Octofitter.LogDensityModel(sys; verbosity=0)
        θt = model.link([1.5, TL_PLX + 2, 0.02])
        val, g = model.∇ℓπcallback(θt)
        @test isfinite(val) && all(isfinite, g)
        gfd = FiniteDiff.finite_difference_gradient(model.ℓπcallback, θt, Val{:central};
            relstep=1e-5, absstep=1e-3)
        @test norm(g .- gfd) / norm(g) < 1e-5
    end
end

@testset "legacy_early_epoch_obs" begin
    trow = tl_row()
    des, tr = tl_design(TL_61CYG), tl_transits(TL_61CYG)
    hrow = (; hip=42, early_epoch_use="tycho2", tyc_recommended=trow.tyc)
    @test legacy_early_epoch_obs(hrow, trow; target=:A, design=des, transits=tr) isa TychoLegacyObs
    @test legacy_early_epoch_obs(hrow, [tl_row(; tyc="1-2-1"), trow]; target=:A,
        design=des, transits=tr) isa TychoLegacyObs
    @test_throws ErrorException legacy_early_epoch_obs(hrow, trow; target=:A)   # no design
    @test legacy_early_epoch_obs(merge(hrow, (; early_epoch_use="none")); target=:A) === nothing
    @test_throws ErrorException legacy_early_epoch_obs(hrow; target=:A, design=des, transits=tr)
    @test_throws ErrorException legacy_early_epoch_obs(merge(hrow, (; early_epoch_use="x")); target=:A)
    # the Hipparcos branch goes to HipparcosLegacyObs (which needs the IAD:
    # with an unknown HIP number and no catalogue it errors there, not here)
    hh = merge(hrow, (; early_epoch_use="hipparcos"))
    err = try
        legacy_early_epoch_obs(hh; target=:A, design=des, transits=tr); nothing
    catch e
        e
    end
    @test !(err isa ErrorException && occursin("legacy_early_epoch_obs", sprint(showerror, err)))
end

@testset "O'Neil design: one catalogue position epoch" begin
    obs = tl_obs()
    D = Octofitter._oneil_epochs(obs, (Octofitter.BodyRefSpec{:b}(),))
    a, b, d = Octofitter._tycleg_cov(obs, obs.plx_gaia)
    @test length(D) == 1 && D.vel == [false] && D.reflex == [true]
    @test only(D.w) ≈ 1 / sqrt(a * d - b^2)
    @test only(D.t) ≈ Octofitter._tycleg_jyear2mjd((obs.epoch_ra + obs.epoch_dec) / 2)
end
