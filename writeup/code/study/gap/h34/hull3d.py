"""3-d convex hull of the lattice points {(s,a,b) in Z^3_{>0}: s^2 a b <= Y}: vertex count vs Y.
The set is downward closed, so hull vertices are Pareto-maximal points; we collect the points with
b = Y // (s^2 a) that are maximal (increasing s or a leaves the set) and run Qhull.
Also the 2-d analogue {ab <= Y} for calibration (vertices ~ c Y^(1/3) ln)."""
import sys, time, json
import numpy as np
from math import isqrt
from scipy.spatial import ConvexHull

def pareto3(Y):
    pts = []
    S = isqrt(Y)
    for s in range(1, S+1):
        A = Y // (s*s)
        a = np.arange(1, A+1, dtype=np.int64)
        b = (Y // (s*s)) // a
        # maximal in a: Y//(s^2 (a+1)) < b
        ma = (Y // (s*s)) // (a+1) < b
        # maximal in s: Y//((s+1)^2 a) < b
        ms = (Y // ((s+1)*(s+1))) // a < b
        keep = ma & ms
        pts.append(np.stack([np.full(keep.sum(), s), a[keep], b[keep]], axis=1))
    P = np.concatenate(pts)
    return P

def pareto2(Y):
    a = np.arange(1, isqrt(Y)+1, dtype=np.int64)
    b = Y // a
    keep = Y // (a+1) < b
    P = np.stack([a[keep], b[keep]], axis=1)
    Q = np.stack([b[keep], a[keep]], axis=1)  # symmetric half
    return np.unique(np.concatenate([P, Q]), axis=0)

out = {}
for Y in [10**4, 10**5, 10**6, 10**7]:
    t = time.time()
    P = pareto3(Y)
    # add the three axis extremes implicitly present (they are Pareto points already: (1,1,Y),(1,Y,1),(S,1,1))
    hull = ConvexHull(P.astype(float))
    V3 = len(hull.vertices)
    P2 = pareto2(Y)
    V2 = len(ConvexHull(P2.astype(float)).vertices)
    out[Y] = dict(pareto_pts=int(len(P)), V3=int(V3), V2=int(V2), secs=round(time.time()-t, 1))
    print(Y, out[Y], flush=True)
Ys = sorted(out)
for i in range(1, len(Ys)):
    e3 = np.log(out[Ys[i]]['V3']/out[Ys[i-1]]['V3'])/np.log(10)
    e2 = np.log(out[Ys[i]]['V2']/out[Ys[i-1]]['V2'])/np.log(10)
    print(f"{Ys[i-1]}->{Ys[i]}: local exponent V3 {e3:.3f}, V2 {e2:.3f}")
json.dump(out, open('hull3d_out.json', 'w'), indent=1)
