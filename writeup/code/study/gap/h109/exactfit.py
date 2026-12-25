#!/usr/bin/env python3
"""Exact-fit partition of the staircase F(x) = floor(Y/x) over the band (z, A], A = isqrt(Y) (gapH109).

An interval [u, u'] of columns is an EXACT FIT if some line l has floor(l(x)) = F(x) for every integer x in it,
i.e. F(x) <= alpha x + beta <= F(x) + 1 - eps.  Greedy left-to-right maximal extension gives the minimum number
M of exact-fit intervals covering the band (the property is hereditary, so greedy is optimal).
Each exact-fit interval is one trapezoid piece; M pieces represent R_Y exactly with no cancellation.
Compared with: Vplus = edges of the lower hull of b+(x) (the hull method), Y^(1/3), c' Y^(1/3) ln(A/z).
Also records interval lengths versus x, hull edge lengths versus x, and the free-line support 8 x^(3/2)/sqrt(Y).
usage: exactfit.py Y [z] [out.json]
"""
import sys, math, json, time
import numpy as np
from scipy.optimize import linprog

Y = int(float(sys.argv[1])); A = math.isqrt(Y)
z = int(float(sys.argv[2])) if len(sys.argv) > 2 and sys.argv[2] != '-' else int(round(Y ** (1 / 3)))
out = sys.argv[3] if len(sys.argv) > 3 else None
xs = np.arange(z + 1, A + 1, dtype=np.int64)
F = Y // xs
EPS = 1e-7

def feasible(i, j):
    """columns xs[i..j] inclusive admit a line with F <= l < F+1 ?"""
    x = xs[i:j + 1].astype(float); f = F[i:j + 1].astype(float)
    # scale x to [0,1] for conditioning: l = a*t + b, t = (x - x0)/L
    x0 = x[0]; L = max(1.0, x[-1] - x[0]); t = (x - x0) / L
    # constraints: -(a t + b) <= -f ; (a t + b) <= f + 1 - eps
    return margin(t, f)[0] > 1e-9

def margin(t, f):
    """maximise m s.t. f + m <= a t + b <= f + 1 - m; returns (m, a, b)"""
    one = np.ones_like(t)
    A_ub = np.vstack([np.column_stack([-t, -one, one]), np.column_stack([t, one, one])])
    b_ub = np.concatenate([-f, f + 1])
    res = linprog(c=[0, 0, -1], A_ub=A_ub, b_ub=b_ub, bounds=[(None, None), (None, None), (None, 0.5)], method='highs')
    if res.status != 0: return (-1.0, 0, 0)
    return (res.x[2], res.x[0], res.x[1])

def exact_fit_partition():
    n = len(xs); i = 0; pieces = []
    while i < n:
        # doubling
        step = 1; j = i
        while j + step < n and feasible(i, j + step):
            j += step; step *= 2
        # binary search in (j, min(n-1, j+step))
        lo, hi = j, min(n - 1, j + step)
        while hi > lo:
            mid = (lo + hi + 1) // 2
            if feasible(i, mid): lo = mid
            else: hi = mid - 1
        pieces.append((int(xs[i]), int(xs[lo])))
        i = lo + 1
    return pieces

def lower_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0: h.pop()
            else: break
        h.append(p)
    return h

t0 = time.time()
pieces = exact_fit_partition()
t1 = time.time()
Bp = [(int(x), int(f) + 1) for x, f in zip(xs, F)]
H = lower_hull(Bp)
Vp = len(H) - 1
law = 0.692543 * Y ** (1 / 3) * math.log(A / z)
print(f"Y={Y:.3g} z={z} A={A} columns={len(xs)}  M(exact-fit)={len(pieces)}  Vplus={Vp}  Y^(1/3)={Y**(1/3):.1f}  law={law:.1f}  M/law={len(pieces)/law:.3f}  Vplus/law={Vp/law:.3f}  M/Vplus={len(pieces)/Vp:.3f}  time={t1-t0:.1f}s")
# lengths versus x, by dyadic block of x
sq = math.sqrt(Y)
def block(x): return int(math.floor(math.log2(x / z)))
rows = []
from collections import defaultdict
pl = defaultdict(list); hl = defaultdict(list)
for u, v in pieces: pl[block(u)].append(v - u + 1)
for (x1, y1), (x2, y2) in zip(H[:-1], H[1:]): hl[block(x1)].append(x2 - x1)
print("dyadic block [z 2^k, z 2^(k+1)):  mean exact-fit length | max | mean hull edge | max | free-line bound 8 x^1.5/sqrt(Y) at block start | hull-spacing law x/(c' Y^1/3)")
for k in sorted(set(pl) | set(hl)):
    xb = z * 2 ** k
    pm = np.mean(pl[k]) if pl[k] else float('nan'); pM = max(pl[k]) if pl[k] else 0
    hm = np.mean(hl[k]) if hl[k] else float('nan'); hM = max(hl[k]) if hl[k] else 0
    fb = 8 * xb ** 1.5 / sq; hs = xb / (0.692543 * Y ** (1 / 3))
    print(f"  k={k} x>={xb:8d}: n_pieces={len(pl[k]):5d} mean={pm:8.1f} max={pM:6d} | n_hull={len(hl[k]):5d} mean={hm:8.1f} max={hM:6d} | free={fb:8.1f} | hullspacing={hs:7.1f}")
    rows.append(dict(k=k, x=xb, n_pieces=len(pl[k]), mean_piece=float(pm), max_piece=int(pM), n_hull=len(hl[k]), mean_hull=float(hm), max_hull=int(hM), free=fb, hullspacing=hs))
# exact verification of the exact-fit representation: recompute the band count from the pieces' lines
if Y <= 10 ** 8:
    total = 0
    for u, v in pieces:
        i = int(u - z - 1); j = int(v - z - 1)
        x = xs[i:j + 1].astype(float); f = F[i:j + 1].astype(float)
        x0 = x[0]; L = max(1.0, x[-1] - x[0]); t = (x - x0) / L
        m, a, b = margin(t, f)
        assert m > 1e-9, (u, v, m)
        l = a * t + b
        assert np.all((l >= f - 1e-9) & (l <= f + 1 - 1e-9)), (u, v)
        vals = np.floor(l + 1e-9)
        assert np.all(vals == f), (u, v)
        total += int(vals.sum())
    direct = int(F.sum())
    print(f"exact-fit representation count={total} direct={direct} match={total == direct}")
if out:
    json.dump(dict(Y=Y, z=z, A=A, M=len(pieces), Vplus=Vp, law=law, pieces=pieces, blocks=rows), open(out, 'w'))
