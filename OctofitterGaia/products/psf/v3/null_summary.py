import sys, h5py, numpy as np
h = h5py.File(sys.argv[1]); xy = h['offsets'][:]; xy = xy if xy.shape[1] == 2 else xy.T; rho = np.hypot(xy[:, 0], xy[:, 1]); E = (5, 8, 10, 12, 13, 14.5); R = ((75, 150), (150, 250), (250, 400), (400, 600))
print('scatter of f/sigma over offsets (median over stars), and five times the scatter of f as a magnitude difference, at 75-150, 150-250, 250-400, 400-600 mas')
for n in h:
    if n == 'offsets': continue
    for a, b in zip(E[:-1], E[1:]):
        g = [h[n][i] for i in h[n] if a <= h[n][i].attrs['G'] < b]; g = [x for x in g if x.attrs['chi2n'] < 2]
        if not g: continue
        z = [np.median([np.sqrt(np.mean((x['f'][:] / x['s'][:])[(rho >= r[0]) & (rho < r[1])]**2)) for x in g]) for r in R]; q = [np.median([np.sqrt(np.mean(x['q1'][:][(rho >= r[0]) & (rho < r[1])])) for x in g]) for r in R]; c = [np.median([-2.5*np.log10(5*np.sqrt(np.mean(x['f'][:][(rho >= r[0]) & (rho < r[1])]**2))) for x in g]) for r in R]
        print(f"{n:8s} G {a}-{b}  n {len(g)}: f/sigma {' '.join(f'{x:.1f}' for x in z)}  (one transit {' '.join(f'{x:.1f}' for x in q)})   5 sd dG {' '.join(f'{x:.1f}' for x in c)}   chi2/n {np.median([x.attrs['chi2n'] for x in g]):.2f}")
