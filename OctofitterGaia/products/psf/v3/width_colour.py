# how much of the star-to-star scatter of width.csv follows the star's colour. usage: width_colour.py width.csv [window files to leave out]
import sys, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1]); d = d[~d.file.isin(sys.argv[2:])]; rs = lambda x: 1.4826*np.median(np.abs(x - np.median(x)))
for n, m in (('G < 12.9', d.G < 12.9), ('G > 12.9', d.G > 12.9)):
    x = d[m & (d.nu > 1.2)]; r = x.nu.rank().corr(x.width.rank()); p = np.polyfit(x.nu, x.width, 1, w=1/np.hypot(x.err, rs(x.width)))
    for _ in range(20): u = x.width - np.polyval(p, x.nu); w = 1/np.maximum(1, np.abs(u)/(2*rs(u))); p = np.polyfit(x.nu, x.width, 1, w=w)
    u = x.width - np.polyval(p, x.nu); print(f'{n}: {len(x)} stars, rank correlation of width with nu_eff {r:+.2f} (chance sd {1/np.sqrt(len(x)-1):.2f}), slope {p[0]/10:+.1f} mas^2 per 0.1, scatter {rs(x.width):.1f} -> {rs(u):.1f} mas^2, stated error {x.err.median():.1f}')
