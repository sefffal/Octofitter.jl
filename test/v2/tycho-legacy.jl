# `TychoLegacyObs` — Legacy-catalogue Tycho-2 observed positions, Recipe B.
#
# The catalogue parquet is not available offline, so the row is synthesised
# with the columns of dr4/v0.3 `tycho2.parquet`. If the environment variable
# `OCTOFITTER_TYCHO2_PARQUET` points at the real file (and Parquet2 is
# loadable), one real row is also exercised.

using Octofitter
using Octofitter: Octofitter, TychoLegacyObs, legacy_early_epoch_obs
using PlanetOrbits
using Distributions, LinearAlgebra, Random, Statistics, Test
using FiniteDiff

const TL_J1991 = Octofitter.hipparcos_catalog_epoch_mjd
const TL_PLX = 25.0     # mas, the "Gaia" parallax of the synthetic star

"A synthetic `tycho2.parquet` row; keywords override columns."
function tl_row(; overrides...)
    ϖG = TL_PLX
    leak = (0.15, -0.08)
    Q = (0.004, 1e-4, 0.0025)
    σ0a, σ0d = 9.0, 7.0                      # without the leak variance
    sa = sqrt(σ0a^2 + ϖG^2 * Q[1]); sd = sqrt(σ0d^2 + ϖG^2 * Q[3])
    ρ = (-0.2 * σ0a * σ0d + ϖG^2 * Q[2]) / (sa * sd)
    ep_ra, ep_dec = 1991.42, 1991.61
    ov = NamedTuple(overrides)
    frame = (get(ov, :frame_dra, 1.1), get(ov, :frame_ddec, -0.6))
    dpm = (0.3, -0.2)
    row = (; tyc="1234-567-1", hip=missing, ra_obs=150.0, dec_obs=35.0,
        epoch_ra=ep_ra, epoch_dec=ep_dec,
        sigma_ra=sa, sigma_dec=sd, corr_radec=ρ,
        frame_dra=frame[1], frame_ddec=frame[2],
        frame_var_aa=0.05, frame_var_ad=0.004, frame_var_dd=0.04,
        plx_leak_ra=leak[1], plx_leak_dec=leak[2],
        plx_leak_q_aa=Q[1], plx_leak_q_ad=Q[2], plx_leak_q_dd=Q[3],
        plx_leak_offset_ra=0.0, plx_leak_offset_dec=0.0,
        # consistent with dpm_g_tg = (d − frame − ϖ_G leak)/(T_G − epoch)
        d_ra=frame[1] + ϖG * leak[1] + dpm[1] * (2017.5 - ep_ra),
        d_dec=frame[2] + ϖG * leak[2] + dpm[2] * (2017.5 - ep_dec),
        dpm_g_tg_ra=dpm[1], dpm_g_tg_dec=dpm[2],
        pos_flag=" ", flags=0)
    return merge(row, ov)
end

"An absolute-frame system at (ra, dec) + offsets at J1991.25."
function tl_system(obs_list; ra=150.0, dec=35.0, dra=0.0, ddec=0.0, plx=TL_PLX,
                   pmra=12.0, pmdec=-30.0, rv=0.0, companion=nothing, free=false)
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

"A row whose datum the system `tl_system(...; kw...)` reproduces exactly."
function tl_matched_row(; sys_kw=(;), row_kw...)
    r0 = tl_row(; row_kw...)
    o0 = TychoLegacyObs(r0; target=:A)
    m = tl_sim(tl_system([o0]; sys_kw...), o0).model
    return tl_row(; row_kw..., frame_dra=-m[1], frame_ddec=-m[2])
end

@testset "datum and covariance follow the recipe" begin
    row = tl_row()
    obs = TychoLegacyObs(row; target=:A)
    @test obs.y == (-row.frame_dra, -row.frame_ddec)
    C = [row.sigma_ra^2 row.corr_radec*row.sigma_ra*row.sigma_dec;
         row.corr_radec*row.sigma_ra*row.sigma_dec row.sigma_dec^2] .+
        [row.frame_var_aa row.frame_var_ad; row.frame_var_ad row.frame_var_dd]
    @test Matrix(obs.Σ) ≈ C
    @test obs.lognorm ≈ -log(2π) - logdet(C) / 2
    # Gaia parallax recovered from the dpm identity
    @test obs.plx_gaia ≈ TL_PLX rtol = 1e-10
    @test TychoLegacyObs(row; target=:A, plx_gaia=20.0).plx_gaia == 20.0
    # Σ(ϖ) = C − ϖ_G² Q + ϖ² Q
    Q = [row.plx_leak_q_aa row.plx_leak_q_ad; row.plx_leak_q_ad row.plx_leak_q_dd]
    @test collect(Octofitter._tycleg_cov(obs, 40.0)) ≈ (C .- TL_PLX^2 .* Q .+ 40.0^2 .* Q)[[1, 3, 4]]
    og = TychoLegacyObs(row; target=:A, leak_variance=:gaia)
    @test collect(Octofitter._tycleg_cov(og, 40.0)) ≈ C[[1, 3, 4]]
    # epochs: Julian years → MJD, separately for α* and δ
    @test obs.epoch_ra ≈ TL_J1991 + (row.epoch_ra - 1991.25) * 365.25
    @test obs.epoch_dec ≈ TL_J1991 + (row.epoch_dec - 1991.25) * 365.25
    # Hipparcos-numbered entries: leak 0, Q 0 → no parallax needed
    rh = tl_row(; plx_leak_ra=0.0, plx_leak_dec=0.0, plx_leak_q_aa=0.0,
        plx_leak_q_ad=0.0, plx_leak_q_dd=0.0, d_ra=NaN, d_dec=NaN)
    @test TychoLegacyObs(rh; target=:A).plx_gaia == 0.0
    # No Gaia counterpart and Q ≠ 0: must pass plx_gaia
    @test_throws ErrorException TychoLegacyObs(tl_row(; d_ra=NaN); target=:A)
    @test_throws ErrorException TychoLegacyObs(row; target=:A, leak_variance=:foo)
end

@testset "requires an absolute frame and ref=Barycentre" begin
    obs = TychoLegacyObs(tl_row(); target=:A)
    A = Octofitter.Body(name="A", variables=@variables begin mass = 1.0 end)
    @test_throws Exception Octofitter.System(name="bad", bodies=[A], observations=[obs],
        variables=(@variables begin plx = 10.0 end))
    obsr = TychoLegacyObs(tl_row(); target=:A, ref=:A)
    @test_throws Exception tl_system([obsr])
end

@testset "zero-residual row: ℓ at its maximum, displacement maps through" begin
    row = tl_matched_row()
    obs = TychoLegacyObs(row; target=:A)
    sys = tl_system([obs])
    s = tl_sim(sys, obs)
    @test maximum(abs, s.resid) < 1e-8
    @test tl_ll(sys, obs) ≈ obs.lognorm        # Σ at ϖ = ϖ_G is the shipped one
    dra, ddec = 4.0, -2.5
    sd = tl_sim(tl_system([obs]; dra, ddec), obs)
    @test sd.resid[1] ≈ -dra atol = 1e-3
    @test sd.resid[2] ≈ -ddec atol = 1e-3
    @test tl_ll(tl_system([obs]; dra, ddec), obs) < tl_ll(sys, obs)
end

@testset "leak: Δϖ moves the model by plx_leak · Δϖ" begin
    row = tl_row()
    obs = TychoLegacyObs(row; target=:A)
    o0 = TychoLegacyObs(tl_row(; plx_leak_ra=0.0, plx_leak_dec=0.0); target=:A, plx_gaia=TL_PLX)
    Δ = 7.0
    m1 = tl_sim(tl_system([obs]; plx=TL_PLX + Δ), obs).model .- tl_sim(tl_system([obs]), obs).model
    m0 = tl_sim(tl_system([o0]; plx=TL_PLX + Δ), o0).model .- tl_sim(tl_system([o0]), o0).model
    @test m1 .- m0 ≈ [row.plx_leak_ra, row.plx_leak_dec] .* Δ rtol = 1e-8
    # offset column adds straight through
    oo = TychoLegacyObs(tl_row(; plx_leak_offset_ra=0.5, plx_leak_offset_dec=-0.3); target=:A)
    @test tl_sim(tl_system([oo]), oo).model .- tl_sim(tl_system([obs]), obs).model ≈ [0.5, -0.3] atol = 1e-9
    # the covariance follows ϖ_model (leak_variance=:model)
    @test tl_sim(tl_system([obs]; plx=TL_PLX + Δ), obs).Σ[1, 1] ≈
        Matrix(obs.Σ)[1, 1] + ((TL_PLX + Δ)^2 - TL_PLX^2) * row.plx_leak_q_aa
end

@testset "companion: instantaneous reflex at the mean epochs" begin
    comp = @variables begin
        mass = 0.01; M = 1.01
        a = 5.0; e = 0.2; i = 0.9; ω = 1.0; Ω = 2.0; tp = 48000.0
    end
    obs = TychoLegacyObs(tl_row(); target=:A)
    sc = tl_sim(tl_system([obs]; companion=comp), obs)
    s0 = tl_sim(tl_system([obs]), obs)
    ctx = tl_ctx(tl_system([obs]; companion=comp), obs)
    tA = Octofitter.ref(ctx, Octofitter.refspec(:A)); bc = Octofitter.ref(ctx, Octofitter.refspec(Octofitter.Barycentre))
    δα = raoff(Octofitter.solutionat(ctx, 1), tA, bc)
    δδ = decoff(Octofitter.solutionat(ctx, 2), tA, bc)
    @test abs(δα) > 0.1
    @test sc.model .- s0.model ≈ [δα, δδ] rtol = 1e-6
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
    row = tl_matched_row()
    obs = TychoLegacyObs(row; target=:A)
    comp = @variables begin
        mass ~ Uniform(0.001, 0.05); M = 1.01
        a = 5.0; e = 0.2; i = 0.9; ω = 1.0; Ω = 2.0; tp = 48000.0
    end
    sys = tl_system([obs]; companion=comp, free=true, rv=-30e3)
    model = Octofitter.LogDensityModel(sys; verbosity=0)
    θt = model.link([1.5, TL_PLX + 2, 0.02])
    v, g = model.∇ℓπcallback(θt)
    @test isfinite(v) && all(isfinite, g)
    # ra ≈ 150° in degrees: a sub-µas FD step drowns in its roundoff, so use
    # a coarse central step (the likelihood is near-quadratic there).
    gfd = FiniteDiff.finite_difference_gradient(model.ℓπcallback, θt, Val{:central};
        relstep=1e-5, absstep=1e-3)
    @test norm(g .- gfd) / norm(g) < 1e-5
end

@testset "legacy_early_epoch_obs" begin
    trow = tl_row()
    hrow = (; hip=42, early_epoch_use="tycho2", tyc_recommended=trow.tyc)
    @test legacy_early_epoch_obs(hrow, trow; target=:A) isa TychoLegacyObs
    @test legacy_early_epoch_obs(hrow, [tl_row(; tyc="1-2-1"), trow]; target=:A) isa TychoLegacyObs
    @test legacy_early_epoch_obs(merge(hrow, (; early_epoch_use="none")); target=:A) === nothing
    @test_throws ErrorException legacy_early_epoch_obs(hrow; target=:A)
end

const TL_REAL = get(ENV, "OCTOFITTER_TYCHO2_ROW_CSV", "")
if !isempty(TL_REAL) && isfile(TL_REAL)
    @testset "real tycho2.parquet row (from $(basename(TL_REAL)))" begin
        tab = Octofitter.CSV.File(TL_REAL)
        for r in tab
            obs = TychoLegacyObs(r; target=:A)
            sys = tl_system([obs]; ra=r.ra_obs, dec=r.dec_obs,
                plx=max(obs.plx_gaia, 2.0),   # ϖ_G is 0 (not needed) for Hipparcos entries
                pmra=r.pm_g_ra, pmdec=r.pm_g_dec)
            @test isfinite(tl_ll(sys, obs))
            model = Octofitter.LogDensityModel(tl_system([obs]; ra=r.ra_obs, dec=r.dec_obs,
                plx=max(obs.plx_gaia, 2.0), pmra=r.pm_g_ra, pmdec=r.pm_g_dec, free=true); verbosity=0)
            θt = model.link([0.0, max(obs.plx_gaia, 2.0)])
            v, g = model.∇ℓπcallback(θt)
            @test isfinite(v) && all(isfinite, g)
        end
    end
end
