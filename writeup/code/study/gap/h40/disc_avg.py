"""Vertices of conv(Z^2 ∩ {x^2 + y^2 <= r^2}) for many radii r; averages of r^(-2/3) f0.

Radii are given by the integer S = 16 r^2 (so r = R + j/4 has S = (4R + j)^2) or by
S = 16 m (r^2 = m integer). The condition x^2 + y^2 <= r^2 is 16(x^2 + y^2) <= S,
so y_max(x) = isqrt(S - 16 x^2) // 4 (exact integer arithmetic).
By the two mirror symmetries, f0 = 2*len(upper hull) - 2*[y_max(xmax) == 0] (the x-extreme
points are shared by both hulls only when they lie on the x-axis; a first version forgot
this and undercounted non-integer radii by 2, caught by the scipy check). Verified against the full lower+upper
computation on small radii (check below) and against scipy in check_scipy.py.
"""
import sys, json, math, time
from math import isqrt

def cross(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])

def upper_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) >= 0:
            h.pop()
        h.append(p)
    return h

def lower_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) <= 0:
            h.pop()
        h.append(p)
    return h

def f0_from_S(S, full=False):
    xmax = isqrt(S) // 4
    up = [(x, isqrt(S - 16*x*x) // 4) for x in range(-xmax, xmax+1)]
    U = upper_hull(up)
    # the x-extreme columns: if y_max(xmax) > 0 the points (xmax, +-y) are distinct
    # vertices joined by a vertical edge; if y_max(xmax) == 0 the single point (xmax, 0)
    # is shared by the upper and the lower hull. Same at -xmax by symmetry.
    shared = 1 if up[-1][1] == 0 else 0
    if full:
        low = [(x, -y) for (x, y) in up]
        L = lower_hull(low)
        return len(L) + len(U) - 2*shared
    return 2*len(U) - 2*shared

def run(R, kind, nrad):
    """kind: 'real' (r = R + j/4), 'int' (r = R + j), 'sqrt' (r^2 = R^2 + j*step)."""
    vals = []
    f0s = []
    rs = []
    if kind == 'real':
        for j in range(nrad):
            S = (4*R + j)**2; r = R + j/4
            f = f0_from_S(S); rs.append(r); f0s.append(f); vals.append(f / r**(2/3))
    elif kind == 'int':
        for j in range(nrad):
            r = R + j; S = 16*r*r
            f = f0_from_S(S); rs.append(r); f0s.append(f); vals.append(f / r**(2/3))
    elif kind == 'sqrt':
        step = max(1, (400*R) // (nrad - 1))
        for j in range(nrad):
            m = R*R + j*step; S = 16*m; r = math.sqrt(m)
            f = f0_from_S(S); rs.append(r); f0s.append(f); vals.append(f / r**(2/3))
    n = len(vals)
    mean = sum(vals)/n
    sd = math.sqrt(sum((v-mean)**2 for v in vals)/(n-1))
    jumps = sum(1 for i in range(1, n) if f0s[i] != f0s[i-1]) / (n-1)
    return dict(R=R, kind=kind, n=n, mean=mean, sd=sd, se=sd/math.sqrt(n), jump_frac=jumps,
                f0_min=min(f0s), f0_max=max(f0s))

if __name__ == '__main__':
    R = int(sys.argv[1]); kind = sys.argv[2]; nrad = int(sys.argv[3])
    # consistency check of the symmetry formula on a few radii
    if R <= 5000:
        for j in (0, 7, 123):
            S = (4*R + j)**2
            assert f0_from_S(S) == f0_from_S(S, full=True), "symmetry formula mismatch"
    t = time.time()
    res = run(R, kind, nrad)
    res['seconds'] = round(time.time() - t, 1)
    print(json.dumps(res))
    with open(f'res_{R}_{kind}.json', 'w') as fh:
        json.dump(res, fh)
