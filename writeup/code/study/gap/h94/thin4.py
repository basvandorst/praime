#!/usr/bin/env python3
"""Thin-regime census of small-nu facets of the 4-ball (h71 criterion).
For every primitive direction v with nu = r^1.5 |v|^-2.5 in [numin, numax] record:
  nu, facet flag, multiplicity, rho_J (first non-empty section radius, normalised to
  covolume 1 of L_v, i.e. divided by n^(1/6)), l1 (shortest vector of L_v, normalised),
  l3proxy (longest LLL row, normalised).
usage: thin4.py r numin numax out.json
"""
import sys, json, math, itertools
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h71')
from facets4 import reps, direction_data, multiplicity

def facet_rho(r, v, w, K, maxj=100000):
    v = np.array(v, dtype=np.int64); n = int(v @ v); r2 = r * r
    nv = math.sqrt(n)
    G = (K @ K.T).astype(float); Ginv = np.linalg.inv(G)
    half = np.sqrt(np.diag(Ginv))
    m0 = math.floor(r * nv)
    for j in range(maxj):
        m = m0 - j
        rho2 = r2 - m * m / n
        if rho2 <= 0:
            return (False, j, 0, 0.0)
        rho = math.sqrt(rho2)
        x0 = m * w
        d = (m / n) * v.astype(float) - x0.astype(float)
        c = Ginv @ (K @ d)
        lo = np.floor(c - rho * half - 1e-9).astype(int); hi = np.ceil(c + rho * half + 1e-9).astype(int)
        rng = [np.arange(lo[i], hi[i] + 1) for i in range(3)]
        C = np.array(np.meshgrid(*rng, indexing='ij')).reshape(3, -1).T
        X = x0[None, :] + C @ K
        inside = (X * X).sum(1) < r2 * (1 - 1e-12)
        cnt = int(inside.sum())
        if cnt > 0:
            if cnt < 4:
                return (False, j, cnt, rho)
            P = C[inside]
            D = (P[1:] - P[0]).astype(float)
            rk = np.linalg.matrix_rank(D, tol=1e-6)
            return (rk == 3, j, cnt, rho)
    return (False, -1, 0, 0.0)

def l1_of(K):
    # shortest nonzero vector among small integer combinations of the LLL rows (exact enough in dim 3)
    best = None
    rows = [np.array(K[i], dtype=np.int64) for i in range(3)]
    for a, b, c in itertools.product(range(-2, 3), repeat=3):
        if a == 0 and b == 0 and c == 0:
            continue
        x = a * rows[0] + b * rows[1] + c * rows[2]
        q = float(x @ x)
        if best is None or q < best:
            best = q
    return math.sqrt(best)

r = float(sys.argv[1]); numin = float(sys.argv[2]); numax = float(sys.argv[3]); out = sys.argv[4]
vmax2 = int((r ** 1.5 / numin) ** 0.8)
vmin2 = int((r ** 1.5 / numax) ** 0.8)
rows = []
nd = 0
for v, n in reps(vmax2):
    if n < vmin2:
        continue
    nu = r ** 1.5 / n ** 1.25
    if not (numin <= nu <= numax):
        continue
    nd += 1
    w, K = direction_data(v)
    f, j, cnt, rho = facet_rho(r, v, w, K)
    scale = n ** (1.0 / 6.0)
    l1 = l1_of(K) / scale
    l3 = max(math.sqrt(float(K[i] @ K[i])) for i in range(3)) / scale
    rows.append((round(nu, 6), int(f), multiplicity(list(v)), round(rho / scale, 5), round(l1, 5), round(l3, 5), int(cnt)))
json.dump({'r': r, 'numin': numin, 'numax': numax, 'ndir': nd, 'rows': rows}, open(out, 'w'))
fac = [x for x in rows if x[1]]
print(f"r={r} directions={nd} facet classes={len(fac)} weighted facets={sum(x[2] for x in fac)}")
