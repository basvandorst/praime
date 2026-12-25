"""Empirical P_facet(mu) from real hulls of balls: for each radius r, for each primitive normal
class |v|^2 = q, the fraction of primitive v (both signs) with |v|^2 = q that carry a facet.
mu = r / q (ball: K = 1/r^2, mu = 1/(|v|^2 sqrt K) = r/|v|^2).  Pooled over radii, binned in mu.
Also splits by |v| to show the approach to the Haar limit.
usage: pfacet_real.py n0 n1 step   (radii sqrt(n))
"""
import sys, json, numpy as np
from collections import defaultdict
from math import gcd, isqrt, pi
from scipy.spatial import ConvexHull
sys.path.insert(0, ".")
from hull3 import surface_points

def facet_normals(P):
    hull = ConvexHull(P.astype(float))
    keys = set()
    for tri in hull.simplices:
        a, b, c = P[tri[0]], P[tri[1]], P[tri[2]]
        n = np.cross(b - a, c - a)
        n = [int(x) for x in n]
        g = gcd(gcd(abs(n[0]), abs(n[1])), abs(n[2]))
        if g == 0:
            continue
        n = [x // g for x in n]
        # outer normal: pointing away from origin (ball centred at 0)
        d = n[0] * int(a[0]) + n[1] * int(a[1]) + n[2] * int(a[2])
        if d < 0:
            n = [-x for x in n]; d = -d
        keys.add((n[0], n[1], n[2], d))
    return keys

def primitive_count(Q):
    """number of primitive integer vectors (both signs) with |v|^2 = q, for q <= Q"""
    cnt = np.zeros(Q + 1, int)
    m = isqrt(Q)
    for x in range(-m, m + 1):
        for y in range(-m, m + 1):
            s = x * x + y * y
            if s > Q:
                continue
            zmax = isqrt(Q - s)
            for z in range(-zmax, zmax + 1):
                if gcd(gcd(abs(x), abs(y)), abs(z)) == 1:
                    cnt[s + z * z] += 1
    return cnt

n0, n1, step = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
Q = int(np.sqrt(n1) / 0.02) + 1   # mu down to 0.02
pc = primitive_count(Q)
rows = []  # (mu, |v|^2, facets, primitives)
for n in range(n0, n1, step):
    r = np.sqrt(n)
    P = surface_points(r)
    keys = facet_normals(P)
    byq = defaultdict(int)
    for (a, b, c, d) in keys:
        byq[a * a + b * b + c * c] += 1
    for q in range(1, Q + 1):
        if pc[q] == 0:
            continue
        rows.append((r / q, q, byq.get(q, 0), pc[q]))
    print(f"n={n} r={r:.2f} facets={len(keys)}", flush=True)
rows = np.array(rows, float)
json.dump(rows.tolist(), open(f"pfacet_rows_{n0}_{n1}_{step}.json", "w"))
# bin in mu (same grid as mc.py)
mus = np.concatenate([np.geomspace(1e-3, 1e-1, 13)[:-1], np.geomspace(1e-1, 10, 25)[:-1], np.geomspace(10, 300, 10)])
edges = np.sqrt(mus[1:] * mus[:-1])
idx = np.digitize(rows[:, 0], edges)
print("mu_center  P_facet_real  n_primitive")
res = []
for i in range(len(mus)):
    sel = idx == i
    if sel.any():
        f = rows[sel, 2].sum(); p = rows[sel, 3].sum()
        res.append(dict(mu=float(mus[i]), P=float(f / p), n=float(p)))
        print(f"{mus[i]:9.4f}  {f/p:.4f}  {int(p)}")
json.dump(res, open(f"pfacet_real_{n0}_{n1}_{step}.json", "w"))
# integral J from the real P (trapezoid in ln mu) + tail
mu_r = np.array([d["mu"] for d in res]); P_r = np.array([d["P"] for d in res])
J = np.trapezoid(mu_r ** (-1.5) * P_r, np.log(mu_r)) + (2 / 3) * mu_r[-1] ** (-1.5)
print(f"J_real = {J:.4f}, C_3 real = {J/(2*1.2020569):.4f}")
