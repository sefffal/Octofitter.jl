# ---------------------------------------------------
# HipTyc catalogue access
#
# Where the files are, and how one star's row gets out of them. Everything
# that changes with a catalogue release (version, URLs, checksums) is in the
# two constants below and nowhere else.
#
# The files are CC BY-NC 4.0, Octofitter is MIT: they are downloaded on request
# (DataDeps, after the user has seen the licence and citation), never vendored.
# They are Parquet; reading them needs the user to load Parquet2, through
# `ext/OctofitterParquet2Ext.jl`. The constructors that take a *row* need
# neither.
# ---------------------------------------------------

"""
The HipTyc release the `HipTyc_DR4_*` DataDeps download: version, DOI, URLs and
SHA-256 checksums (from the release's `SHA256SUMS`). To move to a new catalogue
version, read its `INTERFACE_CHANGES.md`, then edit this.
"""
const HIPTYC_RELEASE = (;
    version="v0.5",
    doi="10.5281/zenodo.25732223",
    hipparcos_url="https://github.com/sefffal/HipTyc/releases/download/v0.5/dr4_v0.5_hipparcos.parquet",
    hipparcos_sha256="1e5332d4cdcc473e619b2e45ce67a951ef62459917749d9e21e133ae28d25175",
    tycho2_url="https://github.com/sefffal/HipTyc/releases/download/v0.5/dr4_v0.5_tycho2.parquet",
    tycho2_sha256="34a1e2ccdbf2fdae8985fd381c150ff3de565623cd45381a9af6f4fbcb57cd8b",
)

"""
The Tycho-2 scan design (`tycho2_scan_design_v1`). It does not depend on the
Gaia release or on the catalogue version.
"""
const TYCHO2_SCAN_DESIGN_RELEASE = (;
    version="v1",
    url="https://github.com/sefffal/HipTyc/releases/download/v0.5/tycho2_scan_design_v1.tar",
    sha256="ef67b2c4bc64a76eb8a008b46ff4f13f25794c61b77ed3eda11dbbf9b1e8f843",
)

function _register_hiptyc_datadeps()
    licence = """
        Authors: William Thompson and Dori Blakely
        License: Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0),
                 https://creativecommons.org/licenses/by-nc/4.0/
        Website: https://github.com/sefffal/HipTyc

        If you use it, please cite https://doi.org/$(HIPTYC_RELEASE.doi) and state the version.
        """
    dep(name, message, url, sha; kw...) = register(DataDep(name, message, url, sha; kw...))
    dep("HipTyc_DR4_Hipparcos", """
        Dataset: HipTyc $(HIPTYC_RELEASE.version), Gaia DR4 edition: Hipparcos calibrated against Gaia DR4
        $licence
        File size: about 120 MB
        """, HIPTYC_RELEASE.hipparcos_url, HIPTYC_RELEASE.hipparcos_sha256)
    dep("HipTyc_DR4_Tycho2", """
        Dataset: HipTyc $(HIPTYC_RELEASE.version), Gaia DR4 edition: Tycho-2 calibrated against Gaia DR4
        $licence
        File size: about 1.1 GB
        """, HIPTYC_RELEASE.tycho2_url, HIPTYC_RELEASE.tycho2_sha256)
    dep("HipTyc_Tycho2_Scan_Design", """
        Dataset: HipTyc Tycho-2 scan design $(TYCHO2_SCAN_DESIGN_RELEASE.version)
        $licence
        File size: about 730 MB
        """, TYCHO2_SCAN_DESIGN_RELEASE.url, TYCHO2_SCAN_DESIGN_RELEASE.sha256;
        post_fetch_method=unpack)
    return nothing
end

"""
    _parquet_rows(path, column, value, columns) -> NamedTuple of vectors

Every row of the Parquet file whose `column` equals `value`, restricted to
those of `columns` the file has. The method lives in the Parquet2 extension.
"""
function _parquet_rows end

function _hiptyc_rows(path, column, value, columns)
    isempty(methods(_parquet_rows)) && error(
        "Reading the HipTyc catalogue files needs Parquet2: run `import Pkg; Pkg.add(\"Parquet2\")` once, then `using Parquet2`. " *
        "(Or pass the star's catalogue row to the constructor instead of its number.)")
    isfile(path) || error("HipTyc: no such file: $path")
    return _parquet_rows(path, column, value, columns)
end

# The one Parquet file of a DataDep folder: no assumption about the name the
# server gave it.
function _hiptyc_file(dir)
    files = filter(endswith(".parquet"), readdir(dir; join=true))
    length(files) == 1 || error("HipTyc: expected one .parquet file in $dir, found $(length(files)).")
    return only(files)
end

# What the two observation types read, plus what a user needs to judge a row.
# `hiptyc_row` returns those the file has.
const _HIPTYC_HIP_COLUMNS = (
    :hip, :source_id, :early_epoch_use, :tyc_recommended, :solution_type, :records_consistent,
    :repaired, :hp_mag, :ra_hip, :dec_hip, :plx_hip, :pmra_hip, :pmdec_hip, :t_star,
    :ra_gaiaframe, :dec_gaiaframe, :frame_dra, :frame_ddec,
    :frame_var_aa, :frame_var_ad, :frame_var_dd, :frame_dpmra, :frame_dpmdec,
    :frame_pm_var_aa, :frame_pm_var_ad, :frame_pm_var_dd,
    :hip_c_aa, :hip_c_ad, :hip_c_dd,
    :hip_cov_ra_ra, :hip_cov_ra_dec, :hip_cov_ra_pmra, :hip_cov_ra_pmdec,
    :hip_cov_dec_dec, :hip_cov_dec_pmra, :hip_cov_dec_pmdec,
    :hip_cov_pmra_pmra, :hip_cov_pmra_pmdec, :hip_cov_pmdec_pmdec,
    :gaia_c_aa, :gaia_c_ad, :gaia_c_dd, :gaia_c_floor, :gaia_k_mag, :gaia_k_nss, :nss_origin,
    :d_ra, :d_dec, :persp_dra, :persp_ddec, :rv_sens_ra, :rv_sens_dec,
    :rv_used, :rv_sigma_used, :rv_source, :rv_reference,
    :tot_c_aa, :tot_c_ad, :tot_c_dd, :pm_g_ra, :pm_g_dec, :d_plx, :chi2_pos, :chi2_dpm_g_hg)

const _HIPTYC_TYC_COLUMNS = (
    :tyc, :hip, :source_id, :recommended_for_hip, :flags, :pos_flag,
    :ra_obs, :dec_obs, :epoch_ra, :epoch_dec, :sigma_ra, :sigma_dec, :corr_radec,
    :frame_dra, :frame_ddec, :frame_var_aa, :frame_var_ad, :frame_var_dd,
    :plx_leak_ra, :plx_leak_dec, :plx_leak_q_aa, :plx_leak_q_ad, :plx_leak_q_dd,
    :plx_gaia, :plx_gaia_error, :gaia_k_mag, :gaia_k_nss,
    :d_ra, :d_dec, :persp_dra, :persp_ddec, :rv_sens_ra, :rv_sens_dec,
    :rv_used, :rv_sigma_used, :rv_source, :rv_reference, :pm_g_ra, :pm_g_dec, :chi2_pm)

function _hiptyc_tycid(id::AbstractString)
    m = match(r"^\s*(?:TYC\s*)?(\d+)-(\d+)-(\d+)\s*$"i, id)
    isnothing(m) && error("HipTyc: \"$id\" is not a Tycho-2 identifier like \"1287-1724-1\".")
    return join((string(parse(Int, c)) for c in m.captures), '-')
end

"""
    hiptyc_row(hip::Integer; catalogue=nothing) -> NamedTuple
    hiptyc_row(tyc::AbstractString; catalogue=nothing) -> NamedTuple

One star's row of the [HipTyc catalogue](https://github.com/sefffal/HipTyc),
Gaia DR4 edition: Hipparcos (by HIP number) or Tycho-2 (by identifier, e.g.
`"1287-1724-1"` or `"TYC 1287-1724-1"`) calibrated against Gaia. It has the
columns [`HipparcosLegacyObs`](@ref) and [`TychoLegacyObs`](@ref) read and those
needed to judge the row; the catalogue's own README defines each.

Requires `using Parquet2`. The file is downloaded on first use (about 120 MB for
Hipparcos, 1.1 GB for Tycho-2) after showing its licence, CC BY-NC 4.0. Pass
`catalogue="path/to/dr4_v0.5_hipparcos.parquet"` to use your own copy.
"""
function hiptyc_row(hip::Integer; catalogue=nothing)
    path = isnothing(catalogue) ? _hiptyc_file(datadep"HipTyc_DR4_Hipparcos") : catalogue
    return _hiptyc_only(_hiptyc_rows(path, :hip, Int(hip), _HIPTYC_HIP_COLUMNS), "HIP $hip", path)
end
function hiptyc_row(tyc::AbstractString; catalogue=nothing)
    id = _hiptyc_tycid(tyc)
    path = isnothing(catalogue) ? _hiptyc_file(datadep"HipTyc_DR4_Tycho2") : catalogue
    return _hiptyc_only(_hiptyc_rows(path, :tyc, id, _HIPTYC_TYC_COLUMNS), "TYC $id", path)
end
export hiptyc_row

function _hiptyc_only(rows, what, path)
    n = length(first(rows))
    n == 1 || error("HipTyc: $what has $n rows in $path.")
    return map(only, rows)
end

"""
    tycho_scan_design(row; directory=nothing) -> (; design, transits)

The Tycho-2 scan design of one HipTyc Tycho-2 `row` (see [`hiptyc_row`](@ref)):
the `design` and `transits` that [`TychoLegacyObs`](@ref) takes. The star's own
Hipparcos scan records are used where the design was built from them, the scan
law ([`tycho_scan_passes`](@ref)) otherwise.

Requires `using Parquet2`. The design (about 730 MB) is downloaded on first use;
pass `directory` to use your own unpacked copy (the folder holding
`tycho2_design.parquet`, `hip_transits.parquet` and `orbits.parquet`).
"""
function tycho_scan_design(row; directory=nothing)
    dir = isnothing(directory) ? joinpath(datadep"HipTyc_Tycho2_Scan_Design", "v1") : directory
    tyc = _tycleg_str(row, :tyc)
    design = _hiptyc_only(_hiptyc_rows(joinpath(dir, "tycho2_design.parquet"), :tyc, tyc,
        (:tyc, :hip, :design_source, :E_aa, :E_ad, :E_da, :E_dd, :b_ra, :b_dec,
         :plx_removed, :pm_ap_ra, :pm_ap_dec, :const_ra, :const_dec)), "TYC $tyc", dir)
    if _tycleg_str(design, :design_source) == "scan_law"
        orbits = _hiptyc_rows(joinpath(dir, "orbits.parquet"), nothing, nothing,
            (:iorb, :epoch, :mx, :my, :mz, :ex, :ey, :ez, :lam_lo, :lam_hi, :rate,
             :earth_x, :earth_y, :earth_z))
        transits = tycho_scan_passes(row.ra_obs, row.dec_obs, orbits)
    else
        transits = _hiptyc_rows(joinpath(dir, "hip_transits.parquet"), :hip, Int(design.hip),
            (:epoch, :cpsi, :spsi, :n_transits, :earth_x, :earth_y, :earth_z))
    end
    return (; design, transits)
end
export tycho_scan_design

"""
    HipparcosLegacyObs(hip::Integer; target, catalogue=nothing, kwargs...)

Look the star up in the HipTyc catalogue with [`hiptyc_row`](@ref) (needs
`using Parquet2`; downloads the file on first use) and construct from its row.
"""
HipparcosLegacyObs(hip::Integer; catalogue=nothing, kwargs...) =
    HipparcosLegacyObs(hiptyc_row(hip; catalogue); kwargs...)

"""
    TychoLegacyObs(tyc::AbstractString; target, catalogue=nothing,
                   scan_design=nothing, kwargs...)

Look the entry up in the HipTyc catalogue with [`hiptyc_row`](@ref) and its scan
design with [`tycho_scan_design`](@ref) (needs `using Parquet2`; downloads both
on first use) and construct from them. `catalogue` and `scan_design` are paths
to your own copies.
"""
function TychoLegacyObs(tyc::AbstractString; catalogue=nothing, scan_design=nothing, kwargs...)
    row = hiptyc_row(tyc; catalogue)
    d = tycho_scan_design(row; directory=scan_design)
    return TychoLegacyObs(row; d.design, d.transits, kwargs...)
end

"""
    legacy_early_epoch_obs(hip::Integer; target, hipparcos=nothing, tycho2=nothing,
                           scan_design=nothing, kwargs...)

The same choice from a HIP number: the rows are looked up with
[`hiptyc_row`](@ref) (needs `using Parquet2`), the Tycho-2 files only if the
catalogue recommends Tycho-2. `hipparcos`, `tycho2` and `scan_design` are paths
to your own copies.
"""
function legacy_early_epoch_obs(hip::Integer; target, hipparcos=nothing, tycho2=nothing,
                                scan_design=nothing, kwargs...)
    row = hiptyc_row(hip; catalogue=hipparcos)
    strip(string(row.early_epoch_use)) == "tycho2" ||
        return legacy_early_epoch_obs(row; target, kwargs...)
    trow = hiptyc_row(String(row.tyc_recommended); catalogue=tycho2)
    d = tycho_scan_design(trow; directory=scan_design)
    return legacy_early_epoch_obs(row, trow; target, d.design, d.transits, kwargs...)
end
