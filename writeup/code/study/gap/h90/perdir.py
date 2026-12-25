#!/usr/bin/env python3
"""Per-direction facet data for the 4-ball (h71 criterion), binned by nu = r^1.5 |v|^-2.5.
usage: perdir.py r numin out.json
"""
import sys, json, math
sys.path.insert(0, '.')
from facets4 import reps, direction_data, facet_dir, multiplicity

r = float(sys.argv[1]); numin = float(sys.argv[2]); out = sys.argv[3]
vmax = (r ** 1.5 / numin) ** 0.4
vmax2 = int(vmax * vmax)
rows = []
for v, n in reps(vmax2):
    w, K = direction_data(v)
    f, j, c = facet_dir(r, v, w, K)
    nu = r ** 1.5 / n ** 1.25
    rows.append((nu, int(f), multiplicity(list(v))))
json.dump({'r': r, 'numin': numin, 'rows': rows}, open(out, 'w'))
# log bins
edges = [0.02 * (10 ** (k / 6)) for k in range(0, 8)]   # 0.02 .. 0.2 in 6 bins of ratio 10^(1/6)... up to ~0.29
tot = [0] * (len(edges) - 1); fac = [0] * (len(edges) - 1)
for nu, f, m in rows:
    for b in range(len(edges) - 1):
        if edges[b] <= nu < edges[b + 1]:
            tot[b] += m; fac[b] += m * f
for b in range(len(edges) - 1):
    c = math.sqrt(edges[b] * edges[b + 1])
    p = fac[b] / tot[b] if tot[b] else float('nan')
    print(f"BIN r={r} nu_c={c:.4f} ndir={tot[b]} facets={fac[b]} P={p:.3e}")
