"""Flux ratio of the 27 catalogued pairs without any PSF: light at the companion's along-scan place minus light at the mirror place, over the peak,
in the primary's windows summed across scan, on transits that scan within ~30 deg of the pair. Compared with DR4's magnitudes and the PSF fits."""
import csv, h5py, numpy as np
T = {int(r['source_id']): r for r in csv.DictReader(open('../win/targets/targets.csv')) if r['kind'] == 'pair'}
out = h5py.File('../out/targets_v1.h5'); rows = []
for f in ('1021', '0011', '5233'):
    h = h5py.File(f'../win/targets/{f}.h5'); w = h['win']; sid = h['stars/source_id'][:]; star = w['star'][:]; S = w['samples']
    g = {k: w[k][:] for k in ['n_ac', 'scan_pos_angle', 'sample_pos_al', 'sample_size_al', 'ea_found', 'gate', 'ea_centroid_pos_al']}
    for i, s in enumerate(sid):
        if int(s) not in T: continue
        a = out[str(s)].attrs; da, dd, ratio = a['truth']; rho = np.hypot(da, dd)
        if rho < 260: continue                                     # closer, the two cores overlap and the difference is not the ratio
        m = np.flatnonzero((star == i) & (g['n_ac'] == 12) & g['ea_found'] & np.isfinite(g['sample_pos_al']) & (g['gate'] >= 0) & (g['gate'] < 16))
        th = np.radians(g['scan_pos_angle'][m]); Dw = da * np.sin(th) + dd * np.cos(th); ok = abs(Dw) > .85 * rho; R = []
        for k, d in zip(m[ok], Dw[ok]):
            c = S[k].sum(1); pos = g['sample_pos_al'][k] + np.arange(18) * g['sample_size_al'][k] - g['ea_centroid_pos_al'][k]
            if not np.isfinite(c).all(): continue
            at = lambda p: np.interp(p, pos, c) if pos[0] < p < pos[-1] else np.nan
            R.append((at(d) - at(-d)) / at(0.))
        R = np.array(R); R = R[np.isfinite(R)]
        if len(R) < 10: continue
        rows.append((rho, ratio, a['fit'][2], np.median(R), 1.4826 * np.median(abs(R - np.median(R))) / np.sqrt(len(R)), len(R), s))
rows.sort(); print('sep [mas]  DR4 ratio  PSF-fit ratio  raw excess          windows  source_id')
for r in rows: print(f'{r[0]:8.0f}  {r[1]:9.3f}  {r[2]:12.3f}   {r[3]:7.3f} +- {r[4]:.3f}   {r[5]:6d}   {r[6]}')
