# `HipparcosLegacyObs` — HipTyc-catalogue Hipparcos positions, Recipe B.
#
# The catalogue parquet is not available offline, so the row is synthesised
# from the real Hipparcos IAD of HIP 1475 (the checked-in G23H fixture): the
# covariances are built exactly the way the catalogue builds them (WRITEUP
# §6.1, §7.2: kH² u² (AᵀWA)⁻¹ + sA² HHᵀ), with frame and Gaia terms chosen by
# hand.

using Octofitter
using Octofitter: Octofitter, HipparcosLegacyObs, HipparcosIADObs, hipparcos_operator
using Octofitter.TypedTables: Table
using Octofitter.CSV
using PlanetOrbits
using Distributions, LinearAlgebra, Random, Statistics, Test
using FiniteDiff

const HL_FIX = joinpath(@__DIR__, "fixtures")
_hl_fixture(name) = Table(CSV.File(joinpath(HL_FIX, name)))
function _hl_onerow(t)
    cols = Tuple(Octofitter.Tables.columnnames(t))
    return NamedTuple{cols}(map(c -> getproperty(t, c)[1], cols))
end
const HL_IAD = (; table=_hl_fixture("g23h-hip-iad.csv"),
    hip_sol=_hl_onerow(_hl_fixture("g23h-hip-sol.csv")))
const HL_SOL = HL_IAD.hip_sol
const HL_KG = 1.6238511966492775     # dr3/v0 model.json
const HL_KH, HL_SA = 1.0107874065940783, 2.3630340567682757
const HL_J1991 = Octofitter.hipparcos_catalog_epoch_mjd

"""
A synthetic `hipparcos.parquet` row for HIP 1475. Keyword overrides replace
columns (e.g. `t_star=0.0`); `pm_scale` inflates the PM block of `hip_cov`
and zeroes its position–PM correlation (for the 2-row ≡ 4-row check).
"""
function hl_row(; t_star=nothing, pm_scale=nothing, overrides...)
    tab = HL_IAD.table
    H5 = hipparcos_operator(tab)
    ok = .!tab.reject
    n = length(tab.epoch)
    A = hcat(tab.cosϕ, tab.sinϕ, tab.parf,
        ((tab.epoch .- HL_J1991) ./ Octofitter.julian_year) .* tab.cosϕ,
        ((tab.epoch .- HL_J1991) ./ Octofitter.julian_year) .* tab.sinϕ)
    W = Diagonal(ifelse.(ok, 1 ./ tab.sres .^ 2, 0.0))
    C5 = HL_KH^2 .* inv(A' * W * A) .+ HL_SA^2 .* (H5 * H5')
    C5 = Symmetric((C5 + C5') / 2)
    ts = isnothing(t_star) ? -(C5[1, 4] + C5[2, 5]) / (C5[4, 4] + C5[5, 5]) : t_star
    if !isnothing(pm_scale)
        C5 = Matrix(C5)
        C5[4:5, :] .= 0; C5[:, 4:5] .= 0
        C5[4, 4] = C5[5, 5] = pm_scale
    end
    J = [1 0 0 ts 0; 0 1 0 0 ts; 0 0 1 0 0]      # (α*, δ at t⋆, ϖ)
    Cc = J * C5 * J'
    k = (:ra, :dec, :plx, :pmra, :pmdec)
    cov = Dict(Symbol(:hip_cov_, k[i], :_, k[j]) => C5[i, j] for i in 1:5 for j in i:5)
    row = (; hip=1475, ra_hip=HL_SOL.radeg, dec_hip=HL_SOL.dedeg, plx_hip=HL_SOL.plx,
        pmra_hip=HL_SOL.pm_ra, pmdec_hip=HL_SOL.pm_de, t_star=ts,
        ra_gaiaframe=HL_SOL.radeg + 1.3 / 3.6e6 / cosd(HL_SOL.dedeg),   # frame term −1.3 mas
        dec_gaiaframe=HL_SOL.dedeg - 0.7 / 3.6e6,
        frame_dpmra=0.05, frame_dpmdec=-0.03,
        frame_var_aa=0.04, frame_var_ad=0.005, frame_var_dd=0.03,
        frame_pm_var_aa=0.002, frame_pm_var_ad=0.0, frame_pm_var_dd=0.002,
        gaia_c_aa=0.30, gaia_c_ad=0.02, gaia_c_dd=0.25,
        hip_c_aa=Cc[1, 1], hip_c_ad=Cc[1, 2], hip_c_dd=Cc[2, 2],
        hip_c_ap=Cc[1, 3], hip_c_dp=Cc[2, 3], hip_c_pp=Cc[3, 3],
        NamedTuple(cov)...)
    return merge(row, NamedTuple(overrides))
end

"""
A system whose absolute frame, at ref_epoch J1991.25, sits at the row's
Gaia-frame Hipparcos position plus (`dra`, `ddec`) mas, with the row's
frame-corrected Hipparcos proper motion plus (`dpmra`, `dpmdec`).
"""
function hl_system(obs_list, row; dra=0.0, ddec=0.0, dpmra=0.0, dpmdec=0.0,
                   companion=nothing, free_dra=false, rv=0.0)
    A = Octofitter.Body(name="A", variables=@variables begin
        mass = 1.0
    end)
    bodies = isnothing(companion) ? [A] :
        [A, Octofitter.Body(name="b", about=A, variables=companion)]
    ra0 = row.ra_gaiaframe; dec0 = row.dec_gaiaframe
    pmra = row.pmra_hip - row.frame_dpmra + dpmra
    pmdec = row.pmdec_hip - row.frame_dpmdec + dpmdec
    vars = free_dra ? (@variables begin
            Δra_mas ~ Normal(0, 10)
            ra = $ra0 + Δra_mas / (3.6e6 * cosd($dec0))
            dec = $(dec0 + ddec / 3.6e6)
            plx = $(HL_SOL.plx)
            pmra = $pmra
            pmdec = $pmdec
            rv = $rv
            ref_epoch = $HL_J1991
        end) : (@variables begin
            ra = $(ra0 + dra / (3.6e6 * cosd(dec0)))
            dec = $(dec0 + ddec / 3.6e6)
            plx = $(HL_SOL.plx)
            pmra = $pmra
            pmdec = $pmdec
            rv = $rv
            ref_epoch = $HL_J1991
        end)
    return Octofitter.System(name="hl", bodies=bodies, observations=obs_list,
        variables=vars, observing_geometry=false)
end

function hl_ctx(sys, obs, θ=Float64[])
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

hl_sim(sys, obs, θ=Float64[]) = Octofitter.simulate(obs, hl_ctx(sys, obs, θ))
hl_ll(sys, obs, θ=Float64[]) = Octofitter.ln_like(obs, hl_ctx(sys, obs, θ))

@testset "operator reproduces the catalogue solution's linear response" begin
    tab = HL_IAD.table
    H5 = hipparcos_operator(tab)
    t = (tab.epoch .- HL_J1991) ./ Octofitter.julian_year
    θ = [1.7, -2.2, 0.9, 0.4, -0.3]
    a = θ[1] .* tab.cosϕ .+ θ[2] .* tab.sinϕ .+ θ[3] .* tab.parf .+
        θ[4] .* t .* tab.cosϕ .+ θ[5] .* t .* tab.sinϕ
    @test H5 * a ≈ θ rtol = 1e-10
end

@testset "datum and covariance follow Recipe B" begin
    row = hl_row()
    obs = HipparcosLegacyObs(row; target=:A, kG=HL_KG, iad=HL_IAD)
    # The published proper motion carries the position to t_star: the
    # catalogue fitted frame_dra/ddec to positions moved that way, so
    # frame_dpm* does not enter the two position rows ...
    @test obs.y[1] ≈ row.pmra_hip * row.t_star
    @test obs.y[2] ≈ row.pmdec_hip * row.t_star
    # ... and is removed from the proper-motion rows.
    obs4 = HipparcosLegacyObs(row; target=:A, kG=HL_KG, iad=HL_IAD, pm_rows=true)
    @test collect(obs4.y) ≈ [0, 0, row.pmra_hip - row.frame_dpmra, row.pmdec_hip - row.frame_dpmdec]
    Σ = [row.hip_c_aa row.hip_c_ad; row.hip_c_ad row.hip_c_dd] .+
        [row.frame_var_aa row.frame_var_ad; row.frame_var_ad row.frame_var_dd] .+
        (HL_KG^2 - 1) .* [row.gaia_c_aa row.gaia_c_ad; row.gaia_c_ad row.gaia_c_dd]
    @test Matrix(obs.Σ) ≈ Σ
    @test_throws ErrorException HipparcosLegacyObs(row; target=:A, kG=HL_KG, iad=HL_IAD, hip_id=99)
    # Needs an absolute frame.
    A = Octofitter.Body(name="A", variables=@variables begin mass = 1.0 end)
    @test_throws Exception Octofitter.System(name="bad", bodies=[A], observations=[obs],
        variables=(@variables begin plx = 10.0 end))
end

@testset "zero orbit, matching frame: χ² is the datum residual" begin
    for pm_rows in (false, true)
        row = hl_row()
        obs = HipparcosLegacyObs(row; target=:A, kG=HL_KG, iad=HL_IAD, pm_rows)
        # Frame exactly at the datum: residual is only the rigorous-vs-linear
        # difference over |t_star| (µas). The two position rows were moved to
        # t_star with the published proper motion (hl_system's is
        # frame-corrected), the proper-motion rows are frame-corrected.
        pm0 = pm_rows ? (;) : (; dpmra=row.frame_dpmra, dpmdec=row.frame_dpmdec)
        s0 = hl_sim(hl_system([obs], row; pm0...), obs)
        @test maximum(abs, s0.resid) < 1e-3
        @test hl_ll(hl_system([obs], row; pm0...), obs) ≈ obs.lognorm - s0.chi2 / 2
        # Displace the barycentre: residual = y − model = −displacement.
        dra, ddec = 4.0, -2.5
        s = hl_sim(hl_system([obs], row; dra, ddec, pm0...), obs)
        @test s.resid[1] ≈ -dra + s0.resid[1] atol = 1e-4
        @test s.resid[2] ≈ -ddec + s0.resid[2] atol = 1e-4
        r = pm_rows ? [-dra, -ddec, 0, 0] : [-dra, -ddec]
        @test s.chi2 ≈ dot(r, obs.Σinv * r) rtol = 1e-4
        if pm_rows
            sp = hl_sim(hl_system([obs], row; dpmra=0.8, dpmdec=-0.6), obs)
            @test sp.resid[3] ≈ -0.8 atol = 1e-6
            @test sp.resid[4] ≈ 0.6 atol = 1e-6
        end
    end
end

@testset "2-row ≡ 4-row when the PM rows are uninformative" begin
    row = hl_row(; t_star=0.0, pm_scale=1e10)
    o2 = HipparcosLegacyObs(row; target=:A, kG=HL_KG, iad=HL_IAD, pm_rows=false)
    o4 = HipparcosLegacyObs(row; target=:A, kG=HL_KG, iad=HL_IAD, pm_rows=true)
    comp = @variables begin
        mass = 0.05; M = 1.05
        a = 3.0; e = 0.3; i = 0.9; ω = 1.0; Ω = 2.0; tp = 48000.0
    end
    s2 = hl_sim(hl_system([o2], row; dra=3.0, ddec=1.0, companion=comp), o2)
    s4 = hl_sim(hl_system([o4], row; dra=3.0, ddec=1.0, companion=comp), o4)
    @test s2.resid ≈ s4.resid[1:2] rtol = 1e-10
    @test s2.chi2 ≈ s4.chi2 rtol = 1e-6
end

@testset "companion enters as H·δa, with the IAD's own sign" begin
    row = hl_row()
    comp = @variables begin
        mass = 0.05; M = 1.05
        a = 3.0; e = 0.3; i = 0.9; ω = 1.0; Ω = 2.0; tp = 48000.0
    end
    obs = HipparcosLegacyObs(row; target=:A, kG=HL_KG, iad=HL_IAD, pm_rows=true)
    iadobs = HipparcosIADObs(; target=:A, iad=HL_IAD, variables=@variables begin
        hip_iad_jitter = 0.0
        iad_Δra = 0.0; iad_Δdec = 0.0; iad_Δplx = 0.0
        iad_pmra = $(HL_SOL.pm_ra); iad_pmdec = $(HL_SOL.pm_de)
    end)
    sysc = hl_system([obs, iadobs], row; companion=comp)
    sys0 = hl_system([obs], row)
    sc = hl_sim(sysc, obs)
    s0 = hl_sim(sys0, obs)
    si = hl_sim(sysc, iadobs)
    tab = HL_IAD.table
    δa = si.Δα_mas .* tab.cosϕ .+ si.Δδ_mas .* tab.sinϕ
    @test maximum(abs, δa) > 0.5           # a real reflex
    Hδa = obs.H * δa
    # model = barycentre + Hδa ⇒ resid shifts by −Hδa
    @test sc.resid .- s0.resid ≈ -Hδa rtol = 1e-8 atol = 1e-10
end

@testset "gradients" begin
    row = hl_row()
    comp = @variables begin
        mass ~ Uniform(0.001, 0.2); M = 1.05
        a = 3.0; e = 0.3; i = 0.9; ω = 1.0; Ω = 2.0; tp = 48000.0
    end
    obs = HipparcosLegacyObs(row; target=:A, kG=HL_KG, iad=HL_IAD, pm_rows=true)
    sys = hl_system([obs], row; companion=comp, free_dra=true, rv=-30e3)
    model = Octofitter.LogDensityModel(sys; verbosity=0)
    θt = model.link([1.5, 0.05])
    v, g = model.∇ℓπcallback(θt)
    @test isfinite(v) && all(isfinite, g)
    gfd = FiniteDiff.finite_difference_gradient(model.ℓπcallback, θt, Val{:central};
        relstep=1e-7, absstep=1e-7)
    @test norm(g .- gfd) / norm(g) < 1e-5
    # Sign: moving the barycentre east past the datum lowers the likelihood
    # once past zero offset, so ∂ℓ/∂Δra < 0 at Δra = +1.5 mas (prior ~ N(0,10)
    # contributes the same sign).
    @test g[1] < 0
end

@testset "v0.3 per-star Gaia scale and floor" begin
    row = hl_row()
    # a dr3/v0-style row has no gaia_k_mag: kG is then required
    @test_throws ErrorException HipparcosLegacyObs(row; target=:A, iad=HL_IAD)
    r3 = merge(NamedTuple(pairs(row)), (gaia_k_mag=1.9, gaia_k_nss=1.774, gaia_c_floor=0.04))
    gc = [r3.gaia_c_aa r3.gaia_c_ad; r3.gaia_c_ad r3.gaia_c_dd]
    base = [r3.hip_c_aa r3.hip_c_ad; r3.hip_c_ad r3.hip_c_dd] .+
           [r3.frame_var_aa r3.frame_var_ad; r3.frame_var_ad r3.frame_var_dd]
    I2 = [1.0 0.0; 0.0 1.0]
    o = HipparcosLegacyObs(r3; target=:A, iad=HL_IAD)                    # NSS factor left out
    @test Matrix(o.Σ) ≈ base .+ (1.9^2 - 1) .* gc .+ 0.04 .* I2
    @test o.kG ≈ 1.9
    on = HipparcosLegacyObs(r3; target=:A, iad=HL_IAD, gaia_k_nss=true)
    @test on.kG ≈ 1.9 * 1.774
    ok = HipparcosLegacyObs(r3; target=:A, iad=HL_IAD, kG=HL_KG)           # scalar override; floor still added
    @test Matrix(ok.Σ) ≈ base .+ (HL_KG^2 - 1) .* gc .+ 0.04 .* I2
    o4 = HipparcosLegacyObs(r3; target=:A, iad=HL_IAD, pm_rows=true)
    @test Matrix(o4.Σ)[3:4, 3:4] ≈ [r3.hip_cov_pmra_pmra r3.hip_cov_pmra_pmdec; r3.hip_cov_pmra_pmdec r3.hip_cov_pmdec_pmdec] .+
        [r3.frame_pm_var_aa r3.frame_pm_var_ad; r3.frame_pm_var_ad r3.frame_pm_var_dd]
end

@testset "O'Neil design: catalogue position (and pm) epochs" begin
    spec = (Octofitter.BodyRefSpec{:b}(),)
    obs = HipparcosLegacyObs(hl_row(); target=:A, kG=HL_KG, iad=HL_IAD, pm_rows=false)
    D = Octofitter._oneil_epochs(obs, spec)
    @test D.t == [obs.epoch_datum] && D.vel == [false]
    @test only(D.w) ≈ 1 / sqrt(det(Matrix(obs.Σ)[1:2, 1:2]))
    obs4 = HipparcosLegacyObs(hl_row(); target=:A, kG=HL_KG, iad=HL_IAD, pm_rows=true)
    D4 = Octofitter._oneil_epochs(obs4, spec)
    @test D4.t == fill(Octofitter.hipparcos_catalog_epoch_mjd, 2)
    @test D4.vel == [false, true]                          # position, then proper motion
    @test D4.w[2] ≈ 1 / sqrt(det(Matrix(obs4.Σ)[3:4, 3:4]))
    @test all(D4.angular) && all(D4.reflex)
end
