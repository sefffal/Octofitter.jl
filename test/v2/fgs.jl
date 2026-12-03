# HST FGS epoch astrometry (`FGSEpochAstromObs`).
#
# The pickle-fgs products are not checked in. Point `PICKLEFGS_PRODUCTS` at a
# directory holding them (default: ../../../pickle-fgs/products relative to the
# package, the layout of the FGS development checkout); missing products skip.

using Octofitter
using Distributions, LinearAlgebra, Test

const FGS_PRODUCT_DIR = get(ENV, "PICKLEFGS_PRODUCTS",
    normpath(joinpath(@__DIR__, "..", "..", "..", "..", "pickle-fgs", "products")))

# FVERS-4 products available in the development checkout, with their embedded
# validation parallax tolerance (the loader's own self-check uses 0.05 mas).
const FGS_PRODUCTS = [
    "eps_eri_fgs1r_epoch_astrometry_v2.fits",
    "barnard_fgs3_epoch_astrometry_v1.fits",
    "14_her_fgs1r_epoch_astrometry_v1.fits",
]

"""
A zero-companion absolute-frame model at a fixed point a few mas / mas yr⁻¹
from REFSOL, every system variable fixed, so the only free parameters are the
observation's own nuisances.
"""
function fgs_fixed_model(path; marginalize=true)
    A = Octofitter.Body(name="A", variables=@variables begin
        mass = 1.0
    end)
    obs = FGSEpochAstromObs(path; host=A, name="FGS", marginalize)
    rs = obs.refsol
    sys = Octofitter.System(name="fgsfixed", bodies=[A], observations=[obs],
        variables=(@variables begin
            ref_epoch = $(obs.ref_epoch_mjd)
            ra = $(rs.ra + 3.0 / 3.6e6 / cosd(rs.dec))
            dec = $(rs.dec - 2.0 / 3.6e6)
            plx = $(rs.parallax + 0.4)
            pmra = $(rs.pmra + 0.3)
            pmdec = $(rs.pmdec - 0.2)
            rv = $(rs.rv_kms * 1e3)
        end))
    return obs, Octofitter.LogDensityModel(sys; verbosity=0)
end

@testset "FGSEpochAstromObs: $(f)" for f in FGS_PRODUCTS
    path = joinpath(FGS_PRODUCT_DIR, f)
    if !isfile(path)
        @info "skipping FGS product test: $path not found"
        continue
    end
    for marginalize in (true, false)
        obs, model = fgs_fixed_model(path; marginalize)
        gls = fgs_gls_fit(obs)
        @test abs(gls.parallax_mas - obs.meta.plx_check_mas) < 0.05
        θ = zeros(model.D)
        v = model.ℓπcallback(model.link(θ))
        @test isfinite(v)
        println("FGS ", f, " marginalize=", marginalize, ": GLS π = ",
            gls.parallax_mas, " (PLXCHK ", obs.meta.plx_check_mas, "), ℓπ(0) = ",
            repr(v))
    end
end

# DR4-anchored products put REFSOL at the DR4 epoch (J2017.5). Nothing may
# assume J2016.0: rewrite a product's REFSOL EPOCH_JYEAR and check the epoch
# that `ref_epoch` must match follows the file.
@testset "FGSEpochAstromObs: REFSOL epoch is read from the file" begin
    src = joinpath(FGS_PRODUCT_DIR, FGS_PRODUCTS[1])
    if !isfile(src)
        @info "skipping REFSOL-epoch test: $src not found"
    else
        CF = Octofitter.FITSIO.CFITSIO
        path = joinpath(mktempdir(), "refsol_2017p5.fits")
        cp(src, path)
        f = Octofitter.FITSIO.FITS(path, "r+")
        h = f["REFSOL"]
        CF.fits_movabs_hdu(f.fitsfile, h.ext)
        CF.fits_write_col(f.fitsfile, CF.fits_get_colnum(f.fitsfile, "EPOCH_JYEAR"), 1, 1, [2017.5])
        close(f)
        obs, model = fgs_fixed_model(path)           # ref_epoch = obs.ref_epoch_mjd
        @test obs.refsol.epoch_jyear == 2017.5
        @test obs.ref_epoch_mjd ≈ 57936.375          # J2017.5 TDB
        @test isfinite(model.ℓπcallback(model.link(zeros(model.D))))
        # A system still at J2016.0 is refused against this product.
        A = Octofitter.Body(name="A", variables=@variables begin mass = 1.0 end)
        obs2 = FGSEpochAstromObs(path; host=A, name="FGS")
        rs = obs2.refsol
        sys = Octofitter.System(name="fgs16", bodies=[A], observations=[obs2],
            variables=(@variables begin
                ref_epoch = 57388.5
                ra = $(rs.ra); dec = $(rs.dec); plx = $(rs.parallax)
                pmra = $(rs.pmra); pmdec = $(rs.pmdec); rv = $(rs.rv_kms * 1e3)
            end))
        @test_throws ErrorException begin
            m16 = Octofitter.LogDensityModel(sys; verbosity=0)
            m16.ℓπcallback(m16.link(zeros(m16.D)))
        end
    end
end

# Regression (v9.1 merge): the companion branch of the FGS likelihood was
# only reached with a massive companion, which the zero-companion tests above
# never exercised; two stale call signatures threw a MethodError there.
@testset "FGSEpochAstromObs: massive companion" begin
    path = joinpath(FGS_PRODUCT_DIR, FGS_PRODUCTS[1])
    if !isfile(path)
        @info "skipping FGS companion test: $path not found"
    else
        lp = map((0.0, 5e-3)) do m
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
            obs = FGSEpochAstromObs(path; host=A, companions=(b,), name="FGS")
            rs = obs.refsol
            sys = Octofitter.System(name="fgscomp", bodies=[A, b], observations=[obs],
                variables=(@variables begin
                    ref_epoch = $(obs.ref_epoch_mjd)
                    ra = $(rs.ra); dec = $(rs.dec); plx = $(rs.parallax)
                    pmra = $(rs.pmra); pmdec = $(rs.pmdec); rv = $(rs.rv_kms * 1e3)
                end))
            model = Octofitter.LogDensityModel(sys; verbosity=0)
            model.ℓπcallback(model.link(zeros(model.D)))
        end
        @test all(isfinite, lp)
        @test lp[1] != lp[2]   # the companion reaches the likelihood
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
