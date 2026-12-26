#!/usr/bin/env python3
"""gapH132 (loop 866): frozen edges on exact hulls at Y = m^2 + j. For each hull edge with direction (q, p') primitive,
frozen iff q p' is a square. Reports: number of frozen edges, their lengths (lattice points on the edge), the displacement
estimate D_pred(j) = sum over frozen edges (1 - rho(x) L_x) with rho(x) = c' Y^(1/3)/x the vertex density and L_x the x-length,
and the generic edge statistics at the same x. usage: frozen_edges.py m0 nm out.json"""
import sys, json, math
import numpy as np
from math import gcd, isqrt
CP = 0.692543094
def hull(Y, z, A):
    a = np.arange(z + 1, A + 1, dtype=np.int64); b = (Y // a) + 1; H = []
    for p in zip(a.tolist(), b.tolist()):
        while len(H) >= 2:
            o, q = H[-2], H[-1]
            if (q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0]) <= 0: H.pop()
            else: break
        H.append(p)
    return H
def issq(n): r = isqrt(n); return r * r == n
m0, nm, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
JS = [-30, -10, -3, -1, 0, 1, 3, 10, 30, 100, 200]
res = {j: dict(nfro=0, Lsum=0.0, Dpred=0.0, pts=[], V=0, lamsum=0.0) for j in JS}
for m in range(m0, m0 + nm):
    Y = m * m; z = int(round(Y ** (1 / 3))); A = isqrt(Y)
    for j in JS:
        H = hull(Y + j, z, A); r = res[j]; r["V"] += len(H)
        for (x1, y1), (x2, y2) in zip(H[:-1], H[1:]):
            dx, dy = x2 - x1, y1 - y2; g = gcd(dx, dy); q, p = dx // g, dy // g
            if issq(q * p):
                r["nfro"] += 1; L = dx; r["Lsum"] += L
                rho = CP * Y ** (1 / 3) / (0.5 * (x1 + x2))
                r["Dpred"] += 1 - rho * L; r["pts"].append(g + 1)
                r["lamsum"] += 2 * (q * p) ** 1.5 / math.sqrt(Y)
summary = {}
for j in JS:
    r = res[j]; n = nm
    pts = np.array(r["pts"]) if r["pts"] else np.array([0])
    summary[j] = dict(V_mean=r["V"] / n, frozen_edges_per_square=r["nfro"] / n, mean_points_on_frozen_edge=float(pts.mean()),
                      Dpred_per_square=r["Dpred"] / n, mean_lambda=r["lamsum"] / max(1, r["nfro"]))
    print(j, {k: round(v, 3) for k, v in summary[j].items()})
json.dump({str(k): v for k, v in summary.items()}, open(out, "w"))
