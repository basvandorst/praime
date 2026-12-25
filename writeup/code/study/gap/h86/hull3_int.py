"""Exact f-vector of the convex hull of the lattice points of the CLOSED ball x^2+y^2+z^2 <= N (N integer).
Surface points (extreme z per (x,y) column) computed with exact integer sqrt; scipy ConvexHull; triangles
merged by exact primitive integer normal and offset.  usage: hull3_int.py N"""
import numpy as np, sys, json, time
from scipy.spatial import ConvexHull
from math import gcd, isqrt

def surface_points(N):
    xmax = isqrt(N)
    pts = []
    for x in range(-xmax, xmax + 1):
        rem = N - x * x
        ymax = isqrt(rem)
        for y in range(-ymax, ymax + 1):
            z = isqrt(rem - y * y)
            pts.append((x, y, z)); pts.append((x, y, -z))
    P = np.unique(np.array(pts, dtype=np.int64), axis=0)
    return P

def fvector(P):
    hull = ConvexHull(P.astype(float))
    f0 = len(hull.vertices)
    keys = set()
    for tri in hull.simplices:
        a, b, c = [tuple(int(t) for t in P[i]) for i in tri]
        ab = (b[0]-a[0], b[1]-a[1], b[2]-a[2]); ac = (c[0]-a[0], c[1]-a[1], c[2]-a[2])
        n = (ab[1]*ac[2]-ab[2]*ac[1], ab[2]*ac[0]-ab[0]*ac[2], ab[0]*ac[1]-ab[1]*ac[0])
        g = gcd(gcd(abs(n[0]), abs(n[1])), abs(n[2]))
        if g == 0:
            continue
        n = tuple(x // g for x in n)
        d = n[0]*a[0] + n[1]*a[1] + n[2]*a[2]
        if n < (0, 0, 0):
            n = tuple(-x for x in n); d = -d
        keys.add((n, d))
    f2 = len(keys)
    return f0, f0 + f2 - 2, f2, len(hull.simplices)

if __name__ == "__main__":
    N = int(sys.argv[1]); t0 = time.time()
    P = surface_points(N)
    f0, f1, f2, ntri = fvector(P)
    aff = 4 * np.pi * N ** 0.75
    res = dict(N=N, npts=int(len(P)), f0=f0, f1=f1, f2=f2, triangles=ntri, f2_over_aff=f2 / aff, seconds=time.time() - t0)
    print(json.dumps(res))
