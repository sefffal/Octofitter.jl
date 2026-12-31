# HipTyc catalogue: which columns the two observation types read, and looking a
# star up in the Parquet files.
#
# The catalogue is CC BY-NC 4.0 and large, so no file of it is used here: the
# Parquet files are written from the synthetic rows of `hipparcos-legacy.jl`
# (`hl_row`) and `tycho-legacy.jl` (`tl_row`, `tl_design`), under the
# catalogue's column names.

using Octofitter
using Octofitter: hiptyc_row, tycho_scan_design
using Parquet2
using Test

# The columns that include perspective acceleration (or had the wrong sign in
# v0.4). Reading one would count perspective twice, since the model propagates
# the barycentre with the system's rv: poison them all.
const HT_PERSP = (; persp_dra=NaN, persp_ddec=NaN, rv_sens_ra=NaN, rv_sens_dec=NaN,
    persp_included_pm_h_ra=NaN, persp_included_pm_hg_ra=NaN, persp_included_pm_tg_ra=NaN,
    pm_h_ra=NaN, pm_h_dec=NaN, pm_hg_ra=NaN, pm_hg_dec=NaN, dpm_g_hg_ra=NaN, dpm_h_hg_ra=NaN,
    pm_tg_ra=NaN, dpm_g_tg_ra=NaN, d_ra=NaN, d_dec=NaN, d_pmra=NaN, d_pmdec=NaN,
    rv_used=NaN, rv_sigma_used=NaN)
ht_hiprow(; kw...) = hl_row(; gaia_k_mag=1.9, gaia_k_nss=1.0, gaia_c_floor=0.0,
    early_epoch_use="hipparcos", tyc_recommended="1-2-1", kw...)

@testset "perspective columns are never read" begin
    for pm_rows in (false, true)
        a = HipparcosLegacyObs(ht_hiprow(); target=:A, iad=HL_IAD, pm_rows)
        b = HipparcosLegacyObs(ht_hiprow(; HT_PERSP...); target=:A, iad=HL_IAD, pm_rows)
        @test a.y == b.y && a.Σ == b.Σ && a.origin == b.origin
    end
    kw = (; design=tl_design(TL_61CYG), transits=tl_transits(TL_61CYG), target=:A)
    a = TychoLegacyObs(tl_row(); kw...)
    b = TychoLegacyObs(tl_row(; HT_PERSP...); kw...)
    @test a.y == b.y && a.Σ0 == b.Σ0 && a.cst == b.cst && a.origin == b.origin
end

@testset "rows without a calibrated datum" begin
    # 240 Hipparcos entries have a frame term but no Gaia counterpart: NaN in
    # pandas, `missing` through some Parquet readers.
    for nul in (NaN, missing)
        row = ht_hiprow(; hip_c_aa=nul, gaia_c_aa=nul, early_epoch_use="none")
        @test_logs (:warn, r"does not recommend") match_mode = :any @test_throws(
            r"no calibrated datum.*gaia_c_aa, hip_c_aa",
            HipparcosLegacyObs(row; target=:A, iad=HL_IAD))
    end
    @test_throws r"no calibrated datum.*sigma_ra" TychoLegacyObs(tl_row(; sigma_ra=NaN);
        design=tl_design(TL_61CYG), transits=tl_transits(TL_61CYG), target=:A)
    # usable, but not what the catalogue recommends
    @test_logs (:warn, r"early_epoch_use = \"tycho2\"") HipparcosLegacyObs(
        ht_hiprow(; early_epoch_use="tycho2"); target=:A, iad=HL_IAD)
end

@testset "lookup by HIP and TYC number" begin
    @test Octofitter._hiptyc_tycid("TYC 1287-1724-1") == "1287-1724-1"
    @test Octofitter._hiptyc_tycid(" 0002-0964-1") == "2-964-1"
    @test_throws r"not a Tycho-2 identifier" hiptyc_row("HD 1"; catalogue="unused")

    mktempdir() do dir
        cols(rows) = (k = keys(first(rows)); NamedTuple{k}(map(c -> [r[c] for r in rows], k)))
        write_(name, rows) = Parquet2.writefile(joinpath(dir, name), rows isa AbstractVector ? cols(rows) : rows)
        hip1 = ht_hiprow()
        hip2 = ht_hiprow(; hip=2, early_epoch_use="tycho2", tyc_recommended=TL_61CYG["tyc"])
        hip3 = ht_hiprow(; hip=3, early_epoch_use="none")
        write_("hipparcos.parquet", [hip3, hip1, hip2])
        # one Hipparcos entry with its own scan records, one Tycho-only
        cyg = tl_row(; hip=104214); only_ = tl_row(TL_TYCONLY; hip=0)
        write_("tycho2.parquet", [only_, cyg])
        write_("tycho2_design.parquet", [merge(tl_design(v), (; hip=h)) for (v, h) in ((TL_TYCONLY, 0), (TL_61CYG, 104214))])
        tr = tl_transits(TL_61CYG); n = length(tr.epoch)
        other = map(c -> c .+ 1, tr)     # another star's records, to be left out
        write_("hip_transits.parquet", (; hip=[fill(5, n); fill(104214, n)], map(vcat, other, tr)...))
        write_("orbits.parquet", NamedTuple(k => collect(Octofitter.Tables.getcolumn(TL_ORBITS, k))
            for k in Octofitter.Tables.columnnames(TL_ORBITS)))
        hipfile, tycfile = joinpath(dir, "hipparcos.parquet"), joinpath(dir, "tycho2.parquet")

        row = hiptyc_row(1475; catalogue=hipfile)
        @test row.hip == 1475 && row.t_star == hip1.t_star
        @test_throws r"HIP 4 has 0 rows" hiptyc_row(4; catalogue=hipfile)
        @test_throws r"no such file" hiptyc_row(4; catalogue=joinpath(dir, "nope.parquet"))

        a = HipparcosLegacyObs(1475; target=:A, iad=HL_IAD, catalogue=hipfile)
        b = HipparcosLegacyObs(hip1; target=:A, iad=HL_IAD)
        @test a.y == b.y && a.Σ == b.Σ && a.H == b.H && a.hip_id == 1475

        for v in (TL_61CYG, TL_TYCONLY)
            t = TychoLegacyObs("TYC " * v["tyc"]; target=:A, catalogue=tycfile, scan_design=dir)
            u = tl_obs(v)
            @test t.y == u.y && t.Σ0 == u.Σ0 && t.cst == u.cst
            @test t.W ≈ u.W && t.t ≈ u.t
            @test t.design_source == v["source"]
        end

        kw = (; target=:A, hipparcos=hipfile, tycho2=tycfile, scan_design=dir)
        @test legacy_early_epoch_obs(1475; kw..., iad=HL_IAD) isa HipparcosLegacyObs
        t = legacy_early_epoch_obs(2; kw...)
        @test t isa TychoLegacyObs && t.tyc == TL_61CYG["tyc"]
        @test legacy_early_epoch_obs(3; kw...) === nothing
    end
end

@testset "DataDeps state the licence and the citation" begin
    for name in ("HipTyc_DR4_Hipparcos", "HipTyc_DR4_Tycho2", "HipTyc_Tycho2_Scan_Design")
        msg = Octofitter.DataDeps.registry[name].extra_message
        @test occursin("CC BY-NC 4.0", msg)
        @test occursin(Octofitter.HIPTYC_RELEASE.doi, msg)
    end
end
