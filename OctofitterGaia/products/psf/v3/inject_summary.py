import sys, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1]); d['cls'] = pd.cut(d.G, [5, 10, 12.9, 15]); rs = lambda x: 1.4826*np.median(np.abs(x - np.median(x)))
print('injected companions found blind (within 25 mas or 15% of the separation); for those found: gain, distance from truth, magnitude error, and the robust sd of (found - true)/sigma in E, N, ln flux')
for k, g in d.groupby(['cls', 'rho', 'dG'], observed=True):
    f = g[g.found == 1]; s = f'G {str(k[0]):14s} {k[1]:4.0f} mas dG {k[2]:4.1f}: {len(f)}/{len(g)}'
    print(s + (f'  gain {f.gain.median():9.0f}  off {f.miss.median():5.1f} mas  dG err {(f.found_dG-f.dG).median():+.2f}  z {rs(f.z_da):.1f} {rs(f.z_dd):.1f} {rs(f.z_lnf):.1f}' if len(f) else '')) 
n = d.drop_duplicates(['G', 'ntransits']); print('best false companion on the untouched stars: median gain', n.gain_null.median(), 'by class', n.groupby('cls', observed=True).gain_null.median().round(0).to_dict())
