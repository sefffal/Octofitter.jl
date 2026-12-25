# HST FGS epoch astrometry files from pickle-fgs. `ru_peg` is an ordinary series (6 epochs,
# F583W); `ff_tau` has two epochs, too few for a parallax.
using Logging

const FGS_TESTDATA = joinpath(@__DIR__, "..", "fgs_testdata")

fgs_host() = Body(name="A", variables=@variables begin
    mass = 1.0
end)
quiet_fgs(f; kw...) = with_logger(NullLogger()) do
    FGSEpochAstromObs(joinpath(FGS_TESTDATA, f); host=fgs_host(), kw...)
end

@testset "a file reproduces its own parallax" begin
    obs = quiet_fgs("ru_peg_fgs1r.fits")
    g = fgs_gls_fit(obs)
    @test obs.meta.plx_measured
    @test g.parallax_mas ≈ obs.meta.plx_check_mas atol = 0.002
    @test g.sigma[3] ≈ obs.meta.plx_check_sigma rtol = 1e-3
    @test_logs (:info, r"self-check") match_mode = :any FGSEpochAstromObs(
        joinpath(FGS_TESTDATA, "ru_peg_fgs1r.fits"); host=fgs_host())
    # explicit reference-frame offsets are the same model as the marginalized covariance
    e = fgs_gls_fit(quiet_fgs("ru_peg_fgs1r.fits"; marginalize=false))
    @test e.parallax_mas ≈ g.parallax_mas atol = 1e-6
    @test e.sigma[3] ≈ g.sigma[3] rtol = 1e-6
end

@testset "two epochs load, and claim no parallax" begin
    obs = quiet_fgs("ff_tau_fgs1r.fits")
    @test length(obs.table.epoch) == 2 && !obs.meta.plx_measured
    g = fgs_gls_fit(obs)
    @test all(isfinite, (g.ra_deg, g.dec_deg, g.parallax_mas))
    @test g.sigma[3] == Inf
    @test_logs (:info, r"too few to measure a parallax") match_mode = :any FGSEpochAstromObs(
        joinpath(FGS_TESTDATA, "ff_tau_fgs1r.fits"); host=fgs_host())
end
