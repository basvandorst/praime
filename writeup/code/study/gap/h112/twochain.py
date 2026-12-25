#!/usr/bin/env python3
"""gapH112: exact-fit pieces from hull geometry.

A line l fits exactly on columns [u, v] iff F(x) <= l(x) < F(x) + 1 for all integer x in [u, v], F = floor(Y/x).
Equivalently the point set B = {(x, F(x)) : x in [u, v]} has vertical width < 1: there is a strip
{l <= y < l + 1} containing B. The minimal vertical-width strip of a point set is bounded by a line through an
edge of its upper hull (or lower hull) and the parallel line through the farthest vertex of the other chain, so
exact-fit feasibility is decided by the LOCAL upper and lower hulls of B over [u, v] (vertical width = max over
edges e of either chain of the vertical distance to the opposite chain's farthest vertex, minimised over e).

This script: (1) checks that the width criterion reproduces h109's exact-fit partition (M = 89, 238, 555 at
Y = 1e6, 1e7, 1e8); (2) measures the local hull sizes of the pieces (how many vertices a Stern-Brocot local walk
would visit per piece) and the GLOBAL chain sizes V+ (lower hull of b+) and V- (upper hull of b); (3) verifies
D_half over the band from the pieces' separating lines.
usage: twochain.py Y
"""
import sys, math, json, time
from fractions import Fraction
import numpy as np

Y = int(float(sys.argv[1])); A = math.isqrt(Y); z = int(round(Y ** (1 / 3)))
xs = np.arange(z + 1, A + 1, dtype=np.int64); F = Y // xs
n = len(xs)

def cross(o, a, b): return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

def upper_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) >= 0: h.pop()
        h.append(p)
    return h

def lower_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) <= 0: h.pop()
        h.append(p)
    return h

def vwidth(i, j):
    """exact vertical width of B over columns xs[i..j] (Fraction), with the upper and lower local hulls."""
    pts = [(int(xs[k]), int(F[k])) for k in range(i, j + 1)]
    U = upper_hull(pts); L = lower_hull(pts)
    if len(pts) <= 2: return Fraction(0), U, L, None
    best = None
    # candidate strips: line through an upper-hull edge, farthest lower vertex below; and vice versa
    for chain, other, sgn in ((U, L, 1), (L, U, -1)):
        for (x1, y1), (x2, y2) in zip(chain[:-1], chain[1:]):
            # vertical distance from (x, y) to the line through the edge: sgn * (line(x) - y)
            w = max(sgn * (Fraction(y1) + Fraction(y2 - y1, x2 - x1) * (x - x1) - y) for x, y in other)
            if best is None or w < best[0]: best = (w, (x1, y1, x2, y2, sgn))
    return best[0], U, L, best[1]

def feasible(i, j):
    w, U, L, _ = vwidth(i, j)
    return w < 1, len(U), len(L)

t0 = time.time()
pieces = []; local_sizes = []; probes = 0
i = 0
while i < n:
    step = 1; j = i
    while j + step < n:
        ok, nu, nl = feasible(i, j + step); probes += 1
        if not ok: break
        j += step; step *= 2
    lo, hi = j, min(n - 1, j + step)
    while hi > lo:
        mid = (lo + hi + 1) // 2
        ok, nu, nl = feasible(i, mid); probes += 1
        if ok: lo = mid
        else: hi = mid - 1
    w, U, L, strip = vwidth(i, lo)
    pieces.append((int(xs[i]), int(xs[lo]))); local_sizes.append((len(U), len(L)))
    i = lo + 1
t1 = time.time()

# global chains
Bpts = [(int(x), int(f)) for x, f in zip(xs, F)]
Vminus = len(upper_hull(Bpts)) - 1          # upper hull of b (the region's hull chain)
Vplus = len(lower_hull([(x, f + 1) for x, f in Bpts])) - 1   # lower hull of b+ (hull-walk chain)
M = len(pieces)
law = 0.692543 * Y ** (1 / 3) * math.log(A / z)

# exact verification: separating line for each piece and the floor sums
total = 0
for (u, v) in pieces:
    i = u - z - 1; j = v - z - 1
    w, U, L, strip = vwidth(i, j)
    if strip is None:
        # one or two points: horizontal line through them works if widths equal
        if j == i: l = lambda x, f0=int(F[i]): Fraction(f0)
        else:
            x1, y1, x2, y2 = int(xs[i]), int(F[i]), int(xs[j]), int(F[j])
            l = lambda x, x1=x1, y1=y1, s=Fraction(y2 - y1, x2 - x1): Fraction(y1) + s * (x - x1)
    else:
        x1, y1, x2, y2, sgn = strip
        s = Fraction(y2 - y1, x2 - x1)
        # strip between the edge line and its parallel at distance w; place l at the lower boundary + eps-free:
        # exact fit needs F <= l < F+1, i.e. all points in (l-1, l]: l = upper boundary of the strip
        off = Fraction(0) if sgn == 1 else w
        l = lambda x, x1=x1, y1=y1, s=s, off=off: Fraction(y1) + s * (x - x1) + off
    for k in range(i, j + 1):
        val = l(int(xs[k])); f = int(F[k])
        assert f <= val < f + 1, (u, v, int(xs[k]), f, val)
        total += math.floor(val)
direct = int(F.sum())

us = np.array(local_sizes)
res = dict(Y=Y, z=z, A=A, columns=n, M=M, Vplus=Vplus, Vminus=Vminus, law=law, probes=probes,
           mean_local_upper=float(us[:, 0].mean()), mean_local_lower=float(us[:, 1].mean()),
           max_local=int(us.max()), probes_per_piece=probes / M, match=(total == direct), time=t1 - t0)
print(json.dumps(res, indent=1))
# distribution of local hull sizes by dyadic block
def block(x): return int(math.floor(math.log2(x / z)))
from collections import defaultdict
bl = defaultdict(list)
for (u, v), (nu, nl) in zip(pieces, local_sizes): bl[block(u)].append((v - u + 1, nu, nl))
for k in sorted(bl):
    arr = np.array(bl[k])
    print(f"block k={k} x>={z*2**k}: pieces={len(arr)} mean_len={arr[:,0].mean():.1f} mean_upper_vertices={arr[:,1].mean():.2f} mean_lower_vertices={arr[:,2].mean():.2f} max={arr[:,1:].max()}")
json.dump(dict(res, pieces=pieces, local_sizes=local_sizes), open(f"tc_{Y}.json", "w"))
