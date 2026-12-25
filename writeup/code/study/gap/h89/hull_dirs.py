"""Vertex count f0 and the number of hull edges whose primitive normal direction has an INTEGER
length (Pythagorean directions), for many radii.  Exact integer arithmetic as in h40/disc_avg.py:
the disc is 16(x^2+y^2) <= S.

kind 'int': r = R + j, S = 16 r^2, j = 0..nrad-1.
kind 'rnd': S uniform random integer in [16 R^2, 16 (R + nrad)^2) (generic real radius r = sqrt(S)/4,
            same r-range as the integer run), seed given.

Edges: the upper chain (x increasing) gives len(U)-1 edges, mirrored below; plus the two vertical
edges at x = +-xmax when y_max(xmax) > 0.  f0 = number of edges = 2 len(U) - 2 [y_max(xmax) == 0].
A primitive edge vector (dx, dy)/g has |v|^2 = n; the direction is Pythagorean iff n is a square.
"""
import sys, json, math, time
from math import isqrt, gcd
import random

def upper_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and (h[-1][0]-h[-2][0])*(p[1]-h[-2][1]) - (h[-1][1]-h[-2][1])*(p[0]-h[-2][0]) >= 0:
            h.pop()
        h.append(p)
    return h

def analyse(S):
    xmax = isqrt(S) // 4
    up = [(x, isqrt(S - 16*x*x) // 4) for x in range(-xmax, xmax+1)]
    U = upper_hull(up)
    shared = 1 if up[-1][1] == 0 else 0
    f0 = 2*len(U) - 2*shared
    pyth = 0
    tsum = 0
    for a, b in zip(U, U[1:]):
        dx = b[0]-a[0]; dy = b[1]-a[1]
        g = gcd(dx, abs(dy)); n = (dx//g)**2 + (dy//g)**2
        t = isqrt(n)
        if t*t == n:
            pyth += 1
    pyth *= 2
    pyth += 2*(1 - shared)        # vertical edges, direction (0,1), t = 1
    return f0, pyth

if __name__ == '__main__':
    R = int(sys.argv[1]); kind = sys.argv[2]; nrad = int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rs, f0s, ps = [], [], []
    t0 = time.time()
    if kind == 'int':
        Ss = [(R + j, 16*(R+j)**2) for j in range(nrad)]
    else:
        rng = random.Random(seed)
        lo, hi = 16*R*R, 16*(R+nrad)**2
        Ss = sorted((math.sqrt(S)/4, S) for S in (rng.randrange(lo, hi) for _ in range(nrad)))
    for r, S in Ss:
        f0, p = analyse(S)
        rs.append(r); f0s.append(f0); ps.append(p)
    vals = [f/r**(2/3) for f, r in zip(f0s, rs)]
    n = len(vals); mean = sum(vals)/n
    sd = math.sqrt(sum((v-mean)**2 for v in vals)/(n-1))
    pv = [p/r**(2/3) for p, r in zip(ps, rs)]
    pm = sum(pv)/n; psd = math.sqrt(sum((v-pm)**2 for v in pv)/(n-1))
    nv = [(f-p)/r**(2/3) for f, p, r in zip(f0s, ps, rs)]
    nm = sum(nv)/n; nsd = math.sqrt(sum((v-nm)**2 for v in nv)/(n-1))
    res = dict(R=R, kind=kind, n=n, seed=seed, mean=mean, sd=sd, se=sd/math.sqrt(n),
               pyth_mean=pm, pyth_se=psd/math.sqrt(n), nonpyth_mean=nm, nonpyth_se=nsd/math.sqrt(n),
               seconds=round(time.time()-t0, 1))
    print(json.dumps(res))
    with open(f'res_{R}_{kind}_{nrad}.json', 'w') as fh:
        json.dump(dict(res, r=rs, f0=f0s, pyth=ps), fh)
