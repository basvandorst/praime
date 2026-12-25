#!/usr/bin/env python3
"""Exact convex hulls of lattice points for three curves; vertex counts vs the law V = C_v * Omega.
Disc, ellipse x^2/4+y^2<=R^2 (full hulls), cubic arc y = x^3/(3R^2) on [0,R] (lower hull of points above).
Plain integers throughout; monotone chain with strict turns (collinear points are not vertices)."""
import sys, json, math, time
from math import isqrt, gcd

CV = 0.549

def cross(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])

def lower_hull(pts):
    """pts sorted by x (strictly increasing). Lower hull, strict left turns only."""
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) <= 0:
            h.pop()
        h.append(p)
    return h

def upper_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) >= 0:
            h.pop()
        h.append(p)
    return h

def edge_stats(h):
    n = len(h) - 1
    two = 0
    for i in range(n):
        dx = h[i+1][0]-h[i][0]; dy = h[i+1][1]-h[i][1]
        if gcd(abs(dx), abs(dy)) == 1:
            two += 1
    return n, two

def disc(R):
    xs = range(-R, R+1)
    low = [(x, -isqrt(R*R - x*x)) for x in xs]
    up = [(x, isqrt(R*R - x*x)) for x in xs]
    L = lower_hull(low); U = upper_hull(up)
    V = len(L) + len(U) - 2
    nL, tL = edge_stats(L); nU, tU = edge_stats(U)
    return V, (tL+tU)/(nL+nU)

def ellipse(R):
    # x^2/4 + y^2 <= R^2  <=>  4y^2 <= 4R^2 - x^2, |x| <= 2R; y_max = floor(sqrt(4R^2-x^2)/2)
    xs = range(-2*R, 2*R+1)
    up = [(x, isqrt(4*R*R - x*x)//2) for x in xs]
    low = [(x, -y) for (x, y) in up]
    L = lower_hull(low); U = upper_hull(up)
    V = len(L) + len(U) - 2
    nL, tL = edge_stats(L); nU, tU = edge_stats(U)
    return V, (tL+tU)/(nL+nU)

def cubic(R):
    D = 3*R*R
    pts = [(x, (x*x*x + D - 1)//D) for x in range(0, R+1)]  # ceil(x^3/(3R^2)); points on or above the curve
    L = lower_hull(pts)
    V = len(L)
    n, t = edge_stats(L)
    return V, t/n

def main():
    out = {}
    jobs = [("disc", disc, 10**4, 2*math.pi), ("disc", disc, 10**5, 2*math.pi),
            ("ellipse", ellipse, 10**4, 2*math.pi*2**(1/3)), ("ellipse", ellipse, 10**5, 2*math.pi*2**(1/3)),
            ("cubic", cubic, 10**5, 0.75*2**(1/3)), ("cubic", cubic, 10**6, 0.75*2**(1/3))]
    for name, f, R, om1 in jobs:
        t0 = time.time()
        V, frac2 = f(R)
        Om = om1 * R**(2/3)
        pred = CV * Om
        out[f"{name}_{R}"] = dict(R=R, V=V, Omega=Om, predicted=pred, ratio=V/pred, Cv_measured=V/Om,
                                  frac2=frac2, seconds=time.time()-t0)
        print(f"{name:8s} R={R:>8d}  V={V:6d}  pred={pred:8.1f}  V/pred={V/pred:.3f}  C_v={V/Om:.3f}  "
              f"frac2={frac2:.3f}  {time.time()-t0:.1f}s", flush=True)
    json.dump(out, open("hulls_output.json", "w"), indent=1)

if __name__ == "__main__":
    main()
