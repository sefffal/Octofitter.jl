# HST FGS epoch astrometry (`FGSEpochAstromObs`).
#
# Everything here runs from the three files in test/fgs_testdata, except the last testset:
# with `PICKLEFGS_PRODUCTS` set to a directory, it also checks every product in there.

using Octofitter
using Distributions, LinearAlgebra, Logging, Test

const FGS_TESTDATA = joinpath(@__DIR__, "..", "fgs_testdata")
fgs_file(star) = joinpath(FGS_TESTDATA, "$(star)_fgs1r.fits")

fgs_quiet(f) = with_logger(f, NullLogger())
fgs_star() = Octofitter.Body(name="A", variables=@variables begin
    mass = 1.0
end)

# A copy of a product with other columns, keywords and extra tables.
function fgs_edited_copy(src, edit)
    path = joinpath(mktempdir(), basename(src))
    cp(src, path)
    chmod(path, 0o644)
    f = Octofitter.FITSIO.FITS(path, "r+")
    edit(f)
    close(f)
    return path
end
function fgs_set_column!(f, hdu, column, values)
    CF = Octofitter.FITSIO.CFITSIO
    CF.fits_movabs_hdu(f.fitsfile, f[hdu].ext)
    CF.fits_write_col(f.fitsfile, CF.fits_get_colnum(f.fitsfile, column), 1, 1, values)
end
function fgs_set_key!(f, key, value)
    CF = Octofitter.FITSIO.CFITSIO
    CF.fits_movabs_hdu(f.fitsfile, 1)
    CF.fits_update_key(f.fitsfile, key, value)
end

"""
A system with every variable fixed, `offsets` (mas, mas/yr) away from REFSOL, so that only the
observation's own nuisances are free.
"""
function fgs_fixed_model(path; offsets=(0.0, 0.0, 0.0, 0.0, 0.0), bodies=nothing,
                         companions=(), ref_epoch=nothing, kw...)
    bodies = isnothing(bodies) ? [fgs_star()] : bodies
    obs = fgs_quiet(() -> FGSEpochAstromObs(path; host=first(bodies), companions, name="FGS", kw...))
    rs = obs.refsol
    ep = isnothing(ref_epoch) ? obs.ref_epoch_mjd : ref_epoch
    sys = Octofitter.System(name="fgsfixed", bodies=bodies, observations=[obs],
        variables=(@variables begin
            ref_epoch = $ep
            ra = $(rs.ra + offsets[1] / 3.6e6 / cosd(rs.dec))
            dec = $(rs.dec + offsets[2] / 3.6e6)
            plx = $(rs.parallax + offsets[3])
            pmra = $(rs.pmra + offsets[4])
            pmdec = $(rs.pmdec + offsets[5])
            rv = $(rs.rv_kms * 1e3)
        end))
    return obs, Octofitter.LogDensityModel(sys; verbosity=0)
end
# Log-likelihood and simulated offsets at given nuisance values.
function fgs_eval(obs, model, nuisances)
    θ = model.arr2nt(nuisances)
    lnlike = Octofitter.make_ln_like(model.system, θ)(model.system, θ)
    return lnlike
end

@testset "a file reproduces its own parallax" begin
    for star in ("ru_peg", "dt_cyg")
        obs = fgs_quiet(() -> FGSEpochAstromObs(fgs_file(star); host=fgs_star()))
        g = fgs_gls_fit(obs)
        @test obs.meta.plx_measured
        @test g.parallax_mas ≈ obs.meta.plx_check_mas atol = 0.002
        @test g.sigma[3] ≈ obs.meta.plx_check_sigma rtol = 1e-3
        @test_logs (:info, r"self-check") match_mode = :any FGSEpochAstromObs(
            fgs_file(star); host=fgs_star())
        # explicit reference-frame offsets are the same model as the marginalized covariance
        e = fgs_gls_fit(fgs_quiet(() -> FGSEpochAstromObs(fgs_file(star); host=fgs_star(), marginalize=false)))
        @test e.parallax_mas ≈ g.parallax_mas atol = 1e-6
        @test e.sigma[3] ≈ g.sigma[3] rtol = 1e-6
    end
end

@testset "two epochs load, and claim no parallax" begin
    obs = fgs_quiet(() -> FGSEpochAstromObs(fgs_file("ff_tau"); host=fgs_star()))
    @test length(obs.table.epoch) == 2 && !obs.meta.plx_measured
    g = fgs_gls_fit(obs)
    @test all(isfinite, (g.ra_deg, g.dec_deg, g.parallax_mas))
    @test g.sigma[3] == Inf
    @test_logs (:info, r"too few to measure a parallax") match_mode = :any FGSEpochAstromObs(
        fgs_file("ff_tau"); host=fgs_star())
end

@testset "the likelihood is the file's own Gaussian" begin
    # A system at REFSOL predicts offsets of zero, apart from the wedge in F5ND epochs, so the
    # log-likelihood can be written down from the FITS columns alone.
    for star in ("ru_peg", "dt_cyg")
        obs, model = fgs_fixed_model(fgs_file(star))
        d, C, Mw = Octofitter.FITSIO.FITS(fgs_file(star)) do f
            e = f["EPOCHS"]
            c(n) = read(e, n)
            w = [3.0, -5.0]
            on = c("IS_F5ND")
            (collect(Iterators.flatten(zip(c("DX_MAS"), c("DY_MAS")))),
             Symmetric(Float64.(read(f["COV_MARG"]))),
             collect(Iterators.flatten(zip(on .* (c("M11") .* w[1] .+ c("M12") .* w[2]),
                                           on .* (c("M21") .* w[1] .+ c("M22") .* w[2])))))
        end
        # the wedge enters for DT Cyg (F5ND) and not for RU Peg (F583W)
        @test any(!iszero, Mw) == (star == "dt_cyg")
        @test fgs_eval(obs, model, [3.0, -5.0]) ≈ logpdf(MvNormal(Mw, C), d) atol = 1e-2
    end
end

@testset "both offset modes build and evaluate" begin
    for marginalize in (true, false)
        obs, model = fgs_fixed_model(fgs_file("dt_cyg");
            marginalize, offsets=(3.0, -2.0, 0.4, 0.3, -0.2))
        @test model.D == 2 + (marginalize ? 0 : size(obs.offset_design, 2))
        @test isfinite(model.ℓπcallback(zeros(model.D)))
        @test all(isfinite, last(model.∇ℓπcallback(zeros(model.D))))
    end
end

# DR4-anchored products put REFSOL at the DR4 epoch (J2017.5). Nothing may assume an epoch:
# rewrite EPOCH_JYEAR and check that the epoch `ref_epoch` must match follows the file.
@testset "the REFSOL epoch is read from the file" begin
    obs, model = fgs_fixed_model(fgs_file("ru_peg"))
    @test obs.ref_epoch_mjd ≈ 57936.375          # J2017.5 TDB
    @test isfinite(model.ℓπcallback(zeros(model.D)))
    # A system at another epoch is refused.
    @test_throws "ref_epoch" begin
        _, m16 = fgs_fixed_model(fgs_file("ru_peg"); ref_epoch=57388.5)
        m16.ℓπcallback(zeros(m16.D))
    end
    path = fgs_edited_copy(fgs_file("ru_peg"),
        f -> fgs_set_column!(f, "REFSOL", "EPOCH_JYEAR", [2016.0]))
    obs16, model16 = fgs_fixed_model(path)
    @test obs16.ref_epoch_mjd ≈ 57388.5
    @test isfinite(model16.ℓπcallback(zeros(model16.D)))
end

@testset "other format versions are refused" begin
    path = fgs_edited_copy(fgs_file("ru_peg"), f -> fgs_set_key!(f, "FVERS", 3))
    @test_throws "FVERS" FGSEpochAstromObs(path; host=fgs_star())
end

# The host's reflex is due to every body of the system. `companions` only says whose light may
# blend into the source, so leaving a dark planet out of it must not change the model. (It used
# to drop the reflex altogether, without a word.)
@testset "a companion moves the star, listed or not" begin
    function lnlike(m; listed)
        A = Octofitter.Body(name="A", variables=@variables begin
            mass = 0.82
            flux_FGS = 1.0
        end)
        b = Octofitter.Body(name="b", about=A, variables=@variables begin
            mass = $m
            P = 2700.0
            e = 0.1
            ω = 0.5
            i = 1.0
            Ω = 2.0
            tp = 57000.0
            flux_FGS = 0.0
        end)
        obs, model = fgs_fixed_model(fgs_file("dt_cyg"); bodies=[A, b],
            companions=listed ? (b,) : ())
        return fgs_eval(obs, model, zeros(model.D))
    end
    @test isfinite(lnlike(0.05; listed=true))
    @test lnlike(0.0; listed=true) == lnlike(0.0; listed=false)
    @test abs(lnlike(0.05; listed=true) - lnlike(0.0; listed=true)) > 0.1
    @test lnlike(0.05; listed=false) ≈ lnlike(0.05; listed=true) rtol = 1e-12
end

# No published file has a LOCKSTATE or DRIFT block, but the format allows them. Write both into a
# copy, with a known crossing and drift added to the data, and check that they are recovered.
@testset "lock-state and drift blocks" begin
    clean = fgs_quiet(() -> FGSEpochAstromObs(fgs_file("dt_cyg"); host=fgs_star()))
    t = clean.table
    m = length(t.epoch)
    jyear = t.tau .+ clean.refsol.epoch_jyear
    member = 3
    cluster = [i == member ? 0 : -1 for i in 1:m]
    δ, rate, t0 = 40.0, 6.0, 2006.0
    w = rate .* (jyear .- t0)
    # a crossing along ideal x and a drift along ideal y
    dx = t.dx .+ (cluster .== 0) .* t.M11 .* δ .+ t.M12 .* w
    dy = t.dy .+ (cluster .== 0) .* t.M21 .* δ .+ t.M22 .* w
    path = fgs_edited_copy(fgs_file("dt_cyg"), function (f)
        fgs_set_column!(f, "EPOCHS", "DX_MAS", dx)
        fgs_set_column!(f, "EPOCHS", "DY_MAS", dy)
        CF = Octofitter.FITSIO.CFITSIO
        CF.fits_movabs_hdu(f.fitsfile, f["EPOCHS"].ext)
        CF.fits_insert_col(f.fitsfile, 1, "LOCK_CLU", "K")
        CF.fits_write_col(f.fitsfile, 1, 1, 1, cluster)
        fgs_set_key!(f, "HASLOCK", true)
        fgs_set_key!(f, "NLOCKC", 1)
        fgs_set_key!(f, "HASDRIFT", true)
        hdr(k, v) = Octofitter.FITSIO.FITSHeader(k, v, fill("", length(k)))
        write(f, ["CLUSTER", "AXIS", "DELTA_MAS", "SIGMA_MAS"], [[0], ["x"], [δ], [1.0]];
            name="LOCKSTATE", header=hdr(["LOCKPRI"], [1000.0]))
        write(f, ["AXIS", "RATE_MASYR", "SIGMA_MASYR"], [["y"], [rate], [1.0]];
            name="DRIFT", header=hdr(["DRFEPOCH", "DRFPRI"], [t0, 10.0]))
    end)
    obs, model = fgs_fixed_model(path)
    @test length(obs.lock_cols) == 1 && obs.lock_members == [[member]]
    @test length(obs.drift_cols) == 1
    @test model.D == 4                                      # wedge (2), locks, drift
    # At the injected values the residuals are those of the clean file. The parameters come in
    # the order of the priors: wedge_x, wedge_y, locks, drift.
    obs0, model0 = fgs_fixed_model(fgs_file("dt_cyg"))
    @test fgs_eval(obs, model, [1.0, 2.0, δ, rate]) ≈ fgs_eval(obs0, model0, [1.0, 2.0]) atol = 1e-6
    # The file-only fit sees the crossing too.
    g = fgs_gls_fit(obs)
    @test abs(g.lock_mas[1] - δ) < 5 * g.lock_sigma_mas[1]
    # Neither block can be left out of a custom `variables`.
    @test_throws "locks" FGSEpochAstromObs(path; host=fgs_star(), variables=@variables begin
        wedge_x ~ Normal(0, 1)
        wedge_y ~ Normal(0, 1)
    end)
end

if haskey(ENV, "PICKLEFGS_PRODUCTS")
    @testset "every product: $f" for f in filter(endswith(".fits"), readdir(ENV["PICKLEFGS_PRODUCTS"]))
        path = joinpath(ENV["PICKLEFGS_PRODUCTS"], f)
        for marginalize in (true, false)
            obs = fgs_quiet(() -> FGSEpochAstromObs(path; host=fgs_star(), marginalize))
            obs.meta.plx_measured || continue
            g = fgs_gls_fit(obs)
            @test g.parallax_mas ≈ obs.meta.plx_check_mas atol = max(0.05, 0.05 * obs.meta.plx_check_sigma)
            @test g.sigma[3] ≈ obs.meta.plx_check_sigma rtol = 0.01
        end
    end
end

@testset "O'Neil design: FGS normal points" begin
    path = joinpath(FGS_PRODUCT_DIR, first(FGS_PRODUCTS))
    if !isfile(path)
        @info "skipping FGS O'Neil design test: $path not found"
    else
        A = Octofitter.Body(name="A", variables=@variables begin mass = 1.0 end)
        obs = FGSEpochAstromObs(path; host=A, name="FGS")
        D = Octofitter._oneil_epochs(obs, (Octofitter.BodyRefSpec{:b}(),))
        @test D.t == obs.table.epoch
        @test D.w ≈ 1 ./ (obs.table.σ_x .* obs.table.σ_y)
        @test all(D.angular) && all(D.reflex) && !any(D.vel)
    end
end
