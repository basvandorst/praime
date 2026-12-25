# gapH127 H-D: check the two exact facts for non-edge directions: phi_v = {delta_v}, j_v = floor(delta_v), and delta_v < lambda_v/2 (1+eps).
import math, numpy as np, sys
from math import gcd
Y = int(float(sys.argv[1])); BETA = 0.41; LAMBDA = 40.0
z = Y ** BETA; A = Y ** 0.5
a = np.arange(int(math.floor(z)) + 1, int(math.floor(A)) + 1, dtype=np.int64); b = (Y // a) + 1
hull = []
for p in zip(a.tolist(), b.tolist()):
    while len(hull) >= 2:
        o, q = hull[-2], hull[-1]
        if (q[0]-o[0])*(p[1]-o[1]) - (q[1]-o[1])*(p[0]-o[0]) <= 0: hull.pop()
        else: break
    hull.append(p)
edges = []  # (slope p'/q, q, p', x-length, k points)
for i in range(len(hull) - 1):
    dx = hull[i+1][0]-hull[i][0]; dy = hull[i][1]-hull[i+1][1]; g = gcd(dx, dy)
    edges.append((dy/dx, dx//g, dy//g, dx, g+1))
slopes = np.array([e[0] for e in edges])
Y1 = Y + 1; n_max = int((LAMBDA * math.sqrt(Y1) / 2) ** (2/3)); smax = Y ** (1 - 2*BETA)
edge_set = {(e[1], e[2]) for e in edges}
cnt = 0; bad_phase = 0; bad_depth = 0; maxratio = 0; nonedge = 0; edge_hits = 0
for q in range(1, math.isqrt(n_max) + 1):
    for p in range(q, min(int(smax*q)+1, n_max//q) + 1):
        if p/q >= smax or gcd(q, p) != 1: continue
        s = p/q
        if s <= slopes.min() or s >= slopes.max(): continue   # inside the chain's slope range only
        cnt += 1
        if (q, p) in edge_set: edge_hits += 1; continue
        nonedge += 1
        i = int(np.searchsorted(-slopes, -s))   # slopes decrease along the chain: edges[i-1].slope > s > edges[i].slope; vertex between = hull[i]
        xi, yi = hull[i]
        n = q*p; G = 2*math.sqrt(n*Y1); m = p*xi + q*yi; delta = m - G; lam = 2*n**1.5/math.sqrt(Y1)
        assert delta >= -1e-9
        phi = math.ceil(G) - G; j = m - math.ceil(G)
        if abs((j + phi) - delta) > 1e-6 or j < 0: bad_phase += 1
        ratio = delta / (lam/2); maxratio = max(maxratio, ratio)
        if ratio >= 1 + 2*lam/(8*G) + 1e-9: bad_depth += 1
print(f"Y={Y}: edges {len(edges)}, directions in slope range {cnt}, edge directions hit {edge_hits}, non-edge {nonedge}; phase/index mismatches {bad_phase}; depth >= lambda/2 violations {bad_depth}; max delta/(lambda/2) = {maxratio:.4f}")
# tiling identity
print("tiling: sum of edge x-lengths", sum(e[3] for e in edges), "= x_last - x_first", hull[-1][0]-hull[0][0])
