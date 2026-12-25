"""Exact f-vector of the convex hull of the lattice points in a ball (or ellipsoid) in R^3.
Uses only the extreme-z surface points (the hull is unchanged), scipy ConvexHull (triangulated),
then groups triangles by their exact primitive integer normal and offset to count true facets.
f0 = number of hull vertices; f2 = facets; f1 from Euler.
usage: hull3.py r [ellipsoid]
"""
import numpy as np, sys, json, time
from scipy.spatial import ConvexHull
from math import gcd

def surface_points(r, ell=False):
    a2 = 4.0 if ell else 1.0   # x^2/a2 + y^2 + z^2 <= r^2
    xmax = int(np.floor(r * np.sqrt(a2)))
    pts = []
    for x in range(-xmax, xmax + 1):
        rem = r * r - x * x / a2
        if rem < 0:
            continue
        ymax = int(np.floor(np.sqrt(rem)))
        ys = np.arange(-ymax, ymax + 1)
        z2 = rem - ys * ys
        z2 = np.maximum(z2, 0)
        zmax = np.floor(np.sqrt(z2) + 1e-9).astype(int)
        # exact check: zmax^2 <= rem; adjust
        while True:
            bad = (zmax.astype(float) ** 2 > rem + 1e-9) & (zmax > 0)
            if not bad.any():
                break
            zmax[bad] -= 1
        xs = np.full(len(ys), x)
        pts.append(np.stack([xs, ys, zmax], 1))
        pts.append(np.stack([xs, ys, -zmax], 1))
    P = np.concatenate(pts)
    P = np.unique(P, axis=0)
    return P

def fvector(P):
    hull = ConvexHull(P.astype(float))
    V = P[hull.vertices]
    f0 = len(hull.vertices)
    keys = set()
    for tri in hull.simplices:
        a, b, c = P[tri[0]], P[tri[1]], P[tri[2]]
        n = np.cross(b - a, c - a).astype(object)
        g = gcd(gcd(abs(int(n[0])), abs(int(n[1]))), abs(int(n[2])))
        if g == 0:
            continue
        n = tuple(int(x) // g for x in n)
        d = int(n[0]) * int(a[0]) + int(n[1]) * int(a[1]) + int(n[2]) * int(a[2])
        if n < (0, 0, 0) or (n[0] == 0 and n[1] == 0 and n[2] < 0):
            n = tuple(-x for x in n); d = -d
        keys.add((n, d))
    f2 = len(keys)
    f1 = f0 + f2 - 2
    return f0, f1, f2, len(hull.simplices)

if __name__ == "__main__":
    r = float(sys.argv[1]); ell = len(sys.argv) > 2 and sys.argv[2] == "ellipsoid"
    t0 = time.time()
    P = surface_points(r, ell)
    f0, f1, f2, ntri = fvector(P)
    aff = 4 * np.pi * (np.sqrt(2) if ell else 1) * r ** 1.5
    res = dict(r=r, body="ellipsoid" if ell else "ball", npts=int(len(P)), f0=f0, f1=f1, f2=f2, triangles=ntri,
               affine_area=aff, f2_over_aff=f2 / aff, f0_over_f2=f0 / f2, f1_over_f2=f1 / f2, seconds=time.time() - t0)
    print(json.dumps(res))
    json.dump(res, open(f"hull_{'ell' if ell else 'ball'}_{int(r)}.json", "w"))
