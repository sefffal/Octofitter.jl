"""Cut AF windows of chosen sources out of the DR4 golden-sample epoch images, with everything needed to place
each window on the sky and to judge it: one HDF5 file per region.

    python -P extract_windows.py <gdr4 root> <out.h5> <region> [--cap N] [--gmin G] [--gmax G] [--ids file]
                                 [--bright G] [--seed S]

Without --ids the sources are calibration singles: an AGIS solution that is not flagged, 5 or 6 parameters,
RUWE < 1.4, ipd_frac_multi_peak <= 5, no neighbour in gaia_source within 2.5" less than 10 mag fainter or within
6" less than 4 mag fainter; all of them brighter than --bright, at most --cap per half magnitude beyond.
The cuts are loose on purpose: the columns to tighten them with are kept.
With --ids (a text file of source_id), exactly those sources that are in the region, no cuts.

Layout of the output:
  /stars/<column>      one row per source: gaia_source columns, neighbour summary (nn_sep, nn_dg, dg3, dg6)
  /win/<column>        one row per window (one AF CCD of one transit), `star` is the zero-based row in /stars
  /win/samples         float32 [window, 18, 12], [along scan, across scan], NaN beyond the window's own size
Arrays are written C-ordered; Julia's HDF5 shows them with the dimensions reversed.
Nothing is converted or interpreted here: electrons as published, background as published (per pixel and second),
flags as published. Columns from the epoch astrometry are prefixed `ea_`, from the CCD photometry `ph_`.
"""
import sys, glob, argparse, time
import numpy as np, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow.dataset as ds
import h5py
from scipy.spatial import cKDTree

NAL, NAC = 18, 12

GS_COLS = ["source_id", "ra", "dec", "parallax", "pmra", "pmdec", "ref_epoch", "radial_velocity", "pseudocolour",
           "nu_eff_used_in_astrometry", "astrometric_params", "astrometric_excess_noise", "astrometric_n_good_obs_al",
           "astrometric_gof_al", "ruwe", "ipd_gof_harmonic_amplitude", "ipd_gof_harmonic_phase", "ipd_frac_multi_peak",
           "ipd_frac_odd_win", "ipd_frac_high_gof", "blended", "phot_g_mean_flux", "phot_g_mean_mag", "phot_bp_mean_mag",
           "phot_rp_mean_mag", "bp_rp", "phot_variable_score", "teff", "logg", "mh", "ag", "ra_error", "dec_error",
           "parallax_error", "pmra_error", "pmdec_error", "astrometric_matched_transits", "visibility_periods_used"]
GS_STR = ["astrometry_origin", "unreliable_astrometry", "phot_variable_flag"]


def fixed(col, n, dtype, fill):
    """A list column whose lists should have `n` elements as an array [row, n]; `fill` where a list or an element is
    missing or the list is shorter (longer lists are cut)."""
    a = col.combine_chunks() if isinstance(col, pa.ChunkedArray) else col
    out = np.full((len(a), n), fill, dtype)
    if len(a) == 0:
        return out
    lens = pc.list_value_length(a).fill_null(0).to_numpy(zero_copy_only=False).astype(np.int64)
    offs = a.offsets.to_numpy().astype(np.int64)[:-1]
    vals = a.values
    if pa.types.is_boolean(vals.type):
        v = vals.fill_null(False).to_numpy(zero_copy_only=False)
    elif pa.types.is_integer(vals.type):
        v = vals.fill_null(0).to_numpy(zero_copy_only=False)
    else:
        v = vals.to_numpy(zero_copy_only=False)
    for k in range(n):
        m = lens > k
        out[m, k] = v[offs[m] + k]
    return out


def scalar(col, dtype, fill):
    a = col.combine_chunks() if isinstance(col, pa.ChunkedArray) else col
    if a.null_count:
        a = a.fill_null(fill)
    return a.to_numpy(zero_copy_only=False).astype(dtype)


def select(gs, a):
    """Calibration singles of a region's gaia_source table (pandas)."""
    g = gs.phot_g_mean_mag.values
    cand = np.isfinite(g) & (g >= a.gmin) & (g < a.gmax)
    xyz = np.c_[np.cos(np.radians(gs.dec.values)) * np.cos(np.radians(gs.ra.values)),
                np.cos(np.radians(gs.dec.values)) * np.sin(np.radians(gs.ra.values)), np.sin(np.radians(gs.dec.values))]
    ok = np.isfinite(g)
    tree = cKDTree(xyz[ok])
    gk = g[ok]
    idx = np.flatnonzero(cand)
    r6 = 2 * np.sin(np.radians(6.0 / 3600) / 2)
    nn_sep = np.full(len(gs), np.nan, np.float32); nn_dg = np.full(len(gs), np.nan, np.float32)
    dg3 = np.full(len(gs), np.inf, np.float32); dg6 = np.full(len(gs), np.inf, np.float32)
    nb = tree.query_ball_point(xyz[idx], r6)
    for i, js in zip(idx, nb):
        js = np.asarray(js)
        if len(js) <= 1:
            continue
        d = np.degrees(2 * np.arcsin(np.linalg.norm(xyz[ok][js] - xyz[i], axis=1) / 2)) * 3600
        m = d > 1e-6
        if not m.any():
            continue
        d, dg = d[m], gk[js][m] - g[i]
        j = np.argmin(d); nn_sep[i], nn_dg[i] = d[j], dg[j]
        dg6[i] = dg.min()
        if (d < 2.5).any():
            dg3[i] = dg[d < 2.5].min()
    gs = gs.assign(nn_sep=nn_sep, nn_dg=nn_dg, dg3=dg3, dg6=dg6)
    if a.ids is not None:
        want = np.loadtxt(a.ids, dtype=np.int64, ndmin=1)
        return gs[gs.source_id.isin(want)].copy()
    q = cand & (gs.astrometry_origin.values == "all_source_astrometry") & (gs.unreliable_astrometry.values == False) \
        & np.isin(gs.astrometric_params.values, (31, 95)) & np.isfinite(gs.parallax.values) & (gs.ruwe.values < 1.4) \
        & (gs.ipd_frac_multi_peak.values <= 5) & (gs.blended.values == 0) & (dg3 > 10) & (dg6 > 4)
    sel = gs[q].copy()
    rng = np.random.default_rng(a.seed)
    keep = []
    half = np.floor(sel.phot_g_mean_mag.values * 2) / 2
    for b in np.unique(half):
        i = np.flatnonzero(half == b)
        if b >= a.bright and len(i) > a.cap:
            i = rng.choice(i, a.cap, replace=False)
        keep.append(i)
    return sel.iloc[np.sort(np.concatenate(keep))].copy() if keep else sel


def main():
    p = argparse.ArgumentParser()
    p.add_argument("root"); p.add_argument("out"); p.add_argument("region")
    p.add_argument("--cap", type=int, default=60); p.add_argument("--gmin", type=float, default=3.0)
    p.add_argument("--gmax", type=float, default=14.5); p.add_argument("--bright", type=float, default=10.5)
    p.add_argument("--ids", default=None); p.add_argument("--seed", type=int, default=1)
    p.add_argument("--maxfiles", type=int, default=0)
    a = p.parse_args()
    t0 = time.time()
    reg = f"region={a.region}"
    gs = ds.dataset(f"{a.root}/GaiaSource/data/{reg}", format="parquet").to_table(columns=GS_COLS + GS_STR).to_pandas()
    sel = select(gs, a).reset_index(drop=True)
    print(f"region {a.region}: {len(gs)} sources, {len(sel)} selected ({time.time() - t0:.0f} s)", flush=True)
    if len(sel) == 0:
        return
    ids = pa.array(sel.source_id.values, pa.int64())
    flt = pc.is_in(ds.field("source_id"), value_set=ids)
    star_of = dict(zip(sel.source_id.values.tolist(), range(len(sel))))

    # Epoch astrometry and CCD photometry of the selected sources, keyed by (source, transit).
    ea = ds.dataset(f"{a.root}/Golden_sample/EpochAstrometryGoldenSample/data/{reg}", format="parquet").to_table(
        columns=["source_id", "transit_id", "ra0", "dec0", "obs_time_tcb", "obs_time_bary_corr", "scan_pos_angle", "zeta",
                 "parallax_factor_al", "parallax_factor_ac", "colour_factor_al", "nu_eff_used_in_astrometry",
                 "centroid_pos_al", "calculated_pos_ac", "centroid_pos_error_al", "ipd_error_al", "used_by_agis_al",
                 "transit_proc_flags", "ccd_proc_flags", "multipeak", "blended", "g_mag", "ac_rate", "sub_pixel_coord", "mu",
                 "source_dist_to_last_ci", "agis_source_excess_noise"], filter=flt)
    E = dict(
        t=fixed(ea["obs_time_tcb"], 10, np.int64, -1), bary=scalar(ea["obs_time_bary_corr"], np.float64, np.nan),
        psi=fixed(ea["scan_pos_angle"], 10, np.float64, np.nan), zeta=scalar(ea["zeta"], np.float32, np.nan),
        pf_al=scalar(ea["parallax_factor_al"], np.float32, np.nan), pf_ac=scalar(ea["parallax_factor_ac"], np.float32, np.nan),
        colfac=fixed(ea["colour_factor_al"], 10, np.float32, np.nan), nu=scalar(ea["nu_eff_used_in_astrometry"], np.float32, np.nan),
        cen=fixed(ea["centroid_pos_al"], 10, np.float64, np.nan), cac=fixed(ea["calculated_pos_ac"], 10, np.float64, np.nan),
        cerr=fixed(ea["centroid_pos_error_al"], 10, np.float32, np.nan), ipderr=fixed(ea["ipd_error_al"], 10, np.float32, np.nan),
        used=fixed(ea["used_by_agis_al"], 10, np.bool_, False), tproc=scalar(ea["transit_proc_flags"], np.int32, 0),
        cproc=fixed(ea["ccd_proc_flags"], 10, np.int32, 0), multipeak=scalar(ea["multipeak"], np.bool_, False),
        blended=scalar(ea["blended"], np.bool_, False), gmag=scalar(ea["g_mag"], np.float32, np.nan),
        ac_rate=scalar(ea["ac_rate"], np.float32, np.nan), subpix=fixed(ea["sub_pixel_coord"], 10, np.float32, np.nan),
        mu=fixed(ea["mu"], 10, np.float32, np.nan), ci=fixed(ea["source_dist_to_last_ci"], 10, np.float32, np.nan),
        excess=scalar(ea["agis_source_excess_noise"], np.float32, np.nan))
    ea_key = {k: i for i, k in enumerate(zip(ea["source_id"].to_numpy().tolist(), ea["transit_id"].to_numpy().tolist()))}
    ph = ds.dataset(f"{a.root}/Golden_sample/EpochPhotometryCcdGoldenSample/data/{reg}", format="parquet").to_table(
        columns=["source_id", "transit_id", "af_flux", "af_flux_error"], filter=flt)
    P = dict(flux=fixed(ph["af_flux"], 9, np.float32, np.nan), err=fixed(ph["af_flux_error"], 9, np.float32, np.nan))
    ph_key = {k: i for i, k in enumerate(zip(ph["source_id"].to_numpy().tolist(), ph["transit_id"].to_numpy().tolist()))}
    print(f"  epoch astrometry {ea.num_rows} transits, CCD photometry {ph.num_rows} ({time.time() - t0:.0f} s)", flush=True)
    del ea, ph

    W = {}          # column -> list of arrays
    def put(name, arr):
        W.setdefault(name, []).append(arr)
    nskip_big = nskip_len = 0
    files = sorted(glob.glob(f"{a.root}/Golden_sample/EpochImageGoldenSample/data/{reg}/**/*.parquet", recursive=True))
    if a.maxfiles:
        files = files[:a.maxfiles]
    for fi, f in enumerate(files):
        im = pq.read_table(f, filters=[("source_id", "in", sel.source_id.values.tolist())])
        n = im.num_rows
        if n == 0:
            continue
        sid = im["source_id"].to_numpy(); tid = im["transit_id"].to_numpy()
        iea = np.array([ea_key.get(k, -1) for k in zip(sid.tolist(), tid.tolist())], np.int64)
        iph = np.array([ph_key.get(k, -1) for k in zip(sid.tolist(), tid.tolist())], np.int64)
        star = np.array([star_of[s] for s in sid.tolist()], np.int32)
        A = dict(
            gates=fixed(im["gates"], 10, np.int32, -1), acq=fixed(im["ccd_acq_flags"], 10, np.int32, 0),
            proc=fixed(im["ccd_proc_flags"], 20, np.int32, 0), alw=fixed(im["al_win_coord"], 10, np.int32, 0),
            acw=fixed(im["ac_win_coord"], 10, np.int32, 0), aocs=fixed(im["aocs_update"], 10, np.int32, 0),
            bg=fixed(im["background"], 10, np.float32, np.nan), bge=fixed(im["background_err"], 10, np.float32, np.nan),
            psi=fixed(im["scan_pos_angle"], 10, np.float64, np.nan), nal=fixed(im["n_samp_al"], 10, np.int32, 0),
            nac=fixed(im["n_samp_ac"], 10, np.int32, 0), pal=fixed(im["sample_pos_al"], 10, np.float32, np.nan),
            pac=fixed(im["sample_pos_ac"], 10, np.float32, np.nan), sal=fixed(im["sample_size_al"], 10, np.float32, np.nan),
            sac=fixed(im["sample_size_ac"], 10, np.float32, np.nan), hal=fixed(im["shear_term_al"], 10, np.float32, np.nan),
            hac=fixed(im["shear_term_ac"], 10, np.float32, np.nan), shape=fixed(im["shape_af"], 10, np.int32, -1),
            geom=fixed(im["ccd_proc_geom"], 10, np.int32, 0), cent=fixed(im["af19_centring"], 10, np.int32, -1))
        S = dict(row=scalar(im["ccd_row"], np.int8, 0), gclass=scalar(im["g_class"], np.int8, -1),
                 tacq=scalar(im["transit_acq_flags"], np.int32, 0), tproc=scalar(im["transit_proc_flags"], np.int32, 0),
                 pf_al=scalar(im["parallax_factor_al"], np.float32, np.nan), pf_ac=scalar(im["parallax_factor_ac"], np.float32, np.nan),
                 rrt=scalar(im["res_ref_time"], np.int32, 0), ra0=scalar(im["ra0"], np.float64, np.nan),
                 dec0=scalar(im["dec0"], np.float64, np.nan))
        col = im["af19_samples"].combine_chunks()
        olen = pc.list_value_length(col).fill_null(0).to_numpy(zero_copy_only=False).astype(np.int64)
        ooff = col.offsets.to_numpy().astype(np.int64)[:-1]
        inner = col.values
        ioff = inner.offsets.to_numpy().astype(np.int64)
        vals = inner.values.to_numpy(zero_copy_only=False)
        for k in range(1, 10):
            has = olen >= k
            ii = ooff[has] + (k - 1)
            cnt = ioff[ii + 1] - ioff[ii]
            nal, nac = A["nal"][has, k], A["nac"][has, k]
            good = (cnt > 0) & (cnt == nal * nac)
            nskip_len += int(((cnt > 0) & ~good).sum())
            fits = good & (nal <= NAL) & (nac <= NAC)
            nskip_big += int((good & ~fits).sum())
            r = np.flatnonzero(has)[fits]
            if len(r) == 0:
                continue
            ii, nal, nac = ii[fits], nal[fits], nac[fits]
            samp = np.full((len(r), NAL, NAC), np.nan, np.float32)
            for (u, v) in set(zip(nal.tolist(), nac.tolist())):
                m = np.flatnonzero((nal == u) & (nac == v))
                g = ioff[ii[m]][:, None] + np.arange(u * v)[None, :]
                samp[m, :u, :v] = vals[g].reshape(len(m), u, v)
            e, q = iea[r], iph[r]
            he, hq = e >= 0, q >= 0
            def fromea(x, kk, fill, dtype):
                o = np.full(len(r), fill, dtype)
                o[he] = x[e[he], kk] if x.ndim == 2 else x[e[he]]
                return o
            put("samples", samp); put("star", star[r]); put("transit_id", tid[r]); put("ccd", np.full(len(r), k, np.int8))
            put("fov", (1 + ((tid[r] >> 15) & 3)).astype(np.int8)); put("row", S["row"][r]); put("g_class", S["gclass"][r])
            put("n_al", nal.astype(np.int8)); put("n_ac", nac.astype(np.int8)); put("gate", A["gates"][r, k])
            put("ccd_acq_flags", A["acq"][r, k]); put("ccd_proc_flags", A["proc"][r, k]); put("ccd_proc_flags2", A["proc"][r, 10 + k]); put("transit_acq_flags", S["tacq"][r])
            put("transit_proc_flags", S["tproc"][r]); put("al_win_coord", A["alw"][r, k]); put("ac_win_coord", A["acw"][r, k])
            put("aocs_update", A["aocs"][r, k]); put("shape_af", A["shape"][r, k]); put("ccd_proc_geom", A["geom"][r, 0])
            put("af19_centring", A["cent"][r, 0]); put("res_ref_time", S["rrt"][r])
            put("background", A["bg"][r, k]); put("background_err", A["bge"][r, k]); put("scan_pos_angle", A["psi"][r, k])
            put("parallax_factor_al", S["pf_al"][r]); put("parallax_factor_ac", S["pf_ac"][r])
            put("sample_pos_al", A["pal"][r, k]); put("sample_pos_ac", A["pac"][r, k]); put("sample_size_al", A["sal"][r, k])
            put("sample_size_ac", A["sac"][r, k]); put("shear_term_al", A["hal"][r, k]); put("shear_term_ac", A["hac"][r, k])
            put("ra0", S["ra0"][r]); put("dec0", S["dec0"][r])
            put("ea_found", he); put("ea_obs_time_tcb", fromea(E["t"], k, -1, np.int64)); put("ea_bary_corr", fromea(E["bary"], 0, np.nan, np.float64))
            put("ea_scan_pos_angle", fromea(E["psi"], k, np.nan, np.float64)); put("ea_zeta", fromea(E["zeta"], 0, np.nan, np.float32))
            put("ea_parallax_factor_al", fromea(E["pf_al"], 0, np.nan, np.float32)); put("ea_parallax_factor_ac", fromea(E["pf_ac"], 0, np.nan, np.float32))
            put("ea_colour_factor_al", fromea(E["colfac"], k, np.nan, np.float32)); put("ea_nu_eff", fromea(E["nu"], 0, np.nan, np.float32))
            put("ea_centroid_pos_al", fromea(E["cen"], k, np.nan, np.float64)); put("ea_calculated_pos_ac", fromea(E["cac"], k, np.nan, np.float64))
            put("ea_centroid_pos_error_al", fromea(E["cerr"], k, np.nan, np.float32)); put("ea_ipd_error_al", fromea(E["ipderr"], k, np.nan, np.float32))
            put("ea_used_by_agis_al", fromea(E["used"], k, False, np.bool_)); put("ea_transit_proc_flags", fromea(E["tproc"], 0, 0, np.int32))
            put("ea_ccd_proc_flags", fromea(E["cproc"], k, 0, np.int32)); put("ea_multipeak", fromea(E["multipeak"], 0, False, np.bool_))
            put("ea_blended", fromea(E["blended"], 0, False, np.bool_)); put("ea_g_mag", fromea(E["gmag"], 0, np.nan, np.float32))
            put("ea_ac_rate", fromea(E["ac_rate"], 0, np.nan, np.float32)); put("ea_sub_pixel_coord", fromea(E["subpix"], k, np.nan, np.float32))
            put("ea_mu", fromea(E["mu"], k, np.nan, np.float32)); put("ea_dist_to_last_ci", fromea(E["ci"], k, np.nan, np.float32))
            put("ea_excess_noise", fromea(E["excess"], 0, np.nan, np.float32))
            o = np.full(len(r), np.nan, np.float32); o[hq] = P["flux"][q[hq], k - 1]; put("ph_af_flux", o)
            o = np.full(len(r), np.nan, np.float32); o[hq] = P["err"][q[hq], k - 1]; put("ph_af_flux_error", o)
        if fi % 5 == 0:
            print(f"  file {fi + 1}/{len(files)}: {sum(len(x) for x in W.get('star', []))} windows ({time.time() - t0:.0f} s)", flush=True)

    with h5py.File(a.out, "w") as h:
        h.attrs["region"] = a.region; h.attrs["args"] = " ".join(sys.argv[1:])
        h.attrs["skipped_larger_than_18x12"] = nskip_big; h.attrs["skipped_length_mismatch"] = nskip_len
        g = h.create_group("stars")
        for c in GS_COLS + ["nn_sep", "nn_dg", "dg3", "dg6"]:
            g[c] = sel[c].values
        for c in GS_STR:
            g[c] = np.array([str(x) for x in sel[c].values], dtype="S32")
        g = h.create_group("win")
        for c, parts in W.items():
            x = np.concatenate(parts)
            if c == "samples":
                g.create_dataset(c, data=x, chunks=(min(len(x), 4096), NAL, NAC))      # uncompressed: Julia has no lzf filter
            else:
                g[c] = x
        nwin = len(g["star"]) if "star" in g else 0
    print(f"done region {a.region}: {len(sel)} stars, {nwin} windows, skipped {nskip_big} oversize and {nskip_len} mismatched "
          f"({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
