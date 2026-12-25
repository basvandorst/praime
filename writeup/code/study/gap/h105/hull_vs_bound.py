#!/usr/bin/env python3
"""Hull edge count over the band versus the model lower bound (gapH105).

Band (z, A], A = floor(sqrt Y). Points b(x) = (x, floor(Y/x)) (in R_Y) and b+(x) = (x, floor(Y/x)+1) (not in R_Y).
  V      = edges of the upper convex hull of {b(x)}
  Vplus  = edges of the lower convex hull of {b+(x)}; the trapezoids strictly below these edges represent R_Y exactly
  LB     = (1/18) * sum_{z < x <= A} min(1, sqrt(Y) x^{-3/2})   (Theorem, every Y)
  law    = c' Y^{1/3} ln(A/z), c' = 0.692543  (vertex law, for comparison)
Also verifies for Y <= 1e8 that the Vplus trapezoid representation reproduces the band count exactly.
usage: hull_vs_bound.py Y [z]
"""
import sys, math
Y = int(float(sys.argv[1])); A = math.isqrt(Y)
z = int(float(sys.argv[2])) if len(sys.argv) > 2 else int(round(Y ** (1 / 3)))
xs = range(z + 1, A + 1)
F = [Y // x for x in xs]

def upper_hull_edges(pts):
    # monotone chain, points sorted by x; upper hull (concave chain); return list of vertices
    h = []
    for p in pts:
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            # keep if turn is clockwise (right turn) for upper hull
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) >= 0: h.pop()
            else: break
        h.append(p)
    return h

def lower_hull_edges(pts):
    h = []
    for p in pts:
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0: h.pop()
            else: break
        h.append(p)
    return h

B = list(zip(xs, F)); Bp = [(x, f + 1) for x, f in B]
U = upper_hull_edges(B); Lw = lower_hull_edges(Bp)
V = len(U) - 1; Vp = len(Lw) - 1
sq = math.sqrt(Y)
S = sum(min(1.0, sq / x ** 1.5) for x in xs)
LB = S / 18
law = 0.692543 * Y ** (1 / 3) * math.log(A / z) if z > 0 else float('nan')
print(f"Y={Y:.3g} z={z} A={A} points={len(B)}")
print(f"V(upper hull of b)={V}  Vplus(lower hull of b+)={Vp}  LB={LB:.1f}  (weighted sum S={S:.1f})  law c'Y^(1/3)ln(A/z)={law:.1f}")
print(f"ratios: V/LB={V/LB:.2f}  Vplus/LB={Vp/LB:.2f}  Vplus/law={Vp/law:.3f}")
if Y <= 10 ** 8:
    # exact check of the trapezoid representation: count of lattice points strictly below each lower-hull edge, summed over columns
    total = 0
    for (x1, y1), (x2, y2) in zip(Lw[:-1], Lw[1:]):
        for x in range(x1, x2 + (1 if (x2, y2) == Lw[-1] else 0)):
            # value of the edge line at x, as a fraction: y = y1 + (y2-y1)(x-x1)/(x2-x1); points with 1 <= y < that value
            num = y1 * (x2 - x1) + (y2 - y1) * (x - x1); den = x2 - x1
            # count of integers y with 1 <= y < num/den  = ceil(num/den) - 1
            cnt = -((-num) // den) - 1
            total += cnt
    direct = sum(F)
    print(f"trapezoid representation count={total} direct band count={direct} match={total == direct}")
