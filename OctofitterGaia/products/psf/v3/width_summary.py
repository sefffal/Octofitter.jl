import sys, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1]); d['cls'] = pd.cut(d.G, [5, 9, 11, 12.9, 13.7, 14.5, 16])
d['grp'] = np.where(d.file.str.startswith(('32', '91', '1021', '0011', '5233')), d.file, 'cal33')
print('extra variance along scan [mas^2]: median over stars, robust star-to-star sd, median stated error, transit scatter over error')
for k, g in d.groupby(['grp', 'cls'], observed=True):
    m = g.width.median(); print(f'{k[0]:10s} G {k[1]}  n {len(g):3d}  {m:7.1f}  {1.4826*(g.width-m).abs().median():6.1f}  {g.err.median():5.1f}  {g.scatter_over_err.median():.2f}   chi2/n {g.chi2n.median():.2f}')
