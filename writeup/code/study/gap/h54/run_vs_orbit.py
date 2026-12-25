#!/usr/bin/env python3
"""gapH54: Lemma 3 (3-d) check. For fixed primitive v, the torsion phase m0 = floor(r|v|) runs over
M = H|v| consecutive integers as r runs over [R, R+H]. The facet indicator depends on m0 only through the
coset m0 sigma_v + L_v (an element of the cyclic group L_v^*/L_v of order n = |v|^2). Lemma 3 claims the
run average of any function of that coset equals the full-orbit average (h50's model: m0 uniform mod n)
up to O(H^{-1/2} (1 + n^{1/8}/sqrt(l1))) -- in particular also for skew v (small l1), where the orbit is a
line of points and equidistribution in fundamental-domain coordinates fails.

Test functions: g_rho(m) = #((m sigma_v + L_v) cap D_rho) for scaled radii rho' = 0.3, 0.6, 1.0, and
F(m) = 1[the coset's points in D_rho are >= 3 and non-collinear] at rho' = 1.0.
"""
import math, random, sys
import numpy as np
sys.path.insert(0, '.')
from dioph_check import basis_Lv, random_primitive

random.seed(7)

def coset_counts(v, rho_scaled_list):
    n = sum(x * x for x in v)
    w, b1, b2 = basis_Lv(v)
    scale = n ** (-0.25)
    vv = np.array(v, dtype=float)
    sigma = np.array(w, dtype=float) - vv / n
    B = np.stack([b1, b2]).astype(float)
    Ginv = np.linalg.inv(B @ B.T)
    ms = np.arange(n)
    P = ms[:, None] * sigma[None, :]            # n x 3, the full orbit
    coords = (P @ B.T) @ Ginv                   # coordinates of m sigma in the basis
    rmax = max(rho_scaled_list) / scale         # unscaled radius
    # enumerate lattice offsets within rmax of the origin region: bound coordinates via Gram
    # crude: take offsets (i, j) with |i b1 + j b2| <= rmax + |b1| + |b2|
    lim = int(rmax / math.sqrt(min(int(b1 @ b1), int(b2 @ b2)))) + 2
    offs = np.array([(i, j) for i in range(-lim, lim + 1) for j in range(-lim, lim + 1)])
    out = {}
    cfrac = coords - np.floor(coords)
    base = (np.floor(coords)) @ B               # lattice point near m sigma
    rel = P - base                              # m sigma reduced into the fundamental cell
    # points of the coset near origin: rel - (i b1 + j b2) for offsets ... we want coset points x = m sigma + l within D_rho:
    # x = rel + (off @ B) for all offsets (rel already in the cell at the origin corner)
    X = rel[:, None, :] + (offs @ B)[None, :, :]   # n x noffs x 3
    d2 = np.sum(X * X, axis=2) * scale ** 2        # scaled squared distances
    for rho in rho_scaled_list:
        inside = d2 < rho * rho
        cnt = inside.sum(axis=1)
        out[rho] = (cnt, inside, X)
    return n, out

def noncollinear3(inside_row, Xrow):
    pts = Xrow[inside_row]
    if len(pts) < 3:
        return 0
    # non-collinear iff some cross product nonzero (points in a plane through origin's translate: use 2-d coords)
    p0 = pts[0]
    d = pts[1:] - p0
    cr = np.cross(d[0], d[1:]) if len(d) > 1 else np.zeros((0, 3))
    return int(np.any(np.abs(cr) > 1e-9))

def main():
    vs = [(31, 7, 2), (20, 20, 1), (33, 4, 0), (17, 23, 29), (40, 9, 0), (25, 25, 25 + 1)]
    rhos = [0.3, 0.6, 1.0]
    print("v, n, l1 | rho' | orbit mean of count | run means (H = 10, 30, 100, 300; 20 random starts each: mean abs diff) | facet-indicator orbit mean, run mean abs diffs")
    for v in vs:
        n, out = coset_counts(v, rhos)
        _, b1, b2 = basis_Lv(v)
        l1 = math.sqrt(min(int(b1 @ b1), int(b2 @ b2)))
        # facet indicator at rho' = 1.0
        cnt1, inside1, X1 = out[1.0]
        F = np.array([noncollinear3(inside1[m], X1[m]) for m in range(n)])
        rows = []
        for rho in rhos:
            cnt = out[rho][0].astype(float)
            orbit = cnt.mean()
            diffs = []
            for H in (10, 30, 100, 300):
                M = int(H * math.sqrt(n))
                ds = []
                for _ in range(20):
                    m0 = random.randint(0, n - 1)
                    idx = (m0 + np.arange(M)) % n
                    ds.append(abs(cnt[idx].mean() - orbit))
                diffs.append(np.mean(ds))
            rows.append((rho, round(orbit, 4), [round(d, 4) for d in diffs]))
        Forbit = F.mean(); Fd = []
        for H in (10, 30, 100, 300):
            M = int(H * math.sqrt(n)); ds = []
            for _ in range(20):
                m0 = random.randint(0, n - 1)
                idx = (m0 + np.arange(M)) % n
                ds.append(abs(F[idx].mean() - Forbit))
            Fd.append(round(float(np.mean(ds)), 4))
        print(v, n, round(l1, 2))
        for r in rows:
            print("   rho'=", r[0], " orbit", r[1], " run|diff|", r[2])
        print("   facet ind. orbit", round(Forbit, 4), " run|diff|", Fd)

if __name__ == '__main__':
    main()
