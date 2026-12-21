"""Hypothesis H (capped affine perimeter), PROOF_512.md: the lower convex hull of the lattice points
above a convex decreasing curve y = f(x), x in [c1, c2], has about

    V(f; c1, c2) = integral_{c1}^{c2} min(1, |f''(x)|^{1/3}) dx

vertices: one per column while the second difference exceeds 1, the cube root of the curvature after
that (the affine perimeter of smooth convex curves, Barany-Larman).  The hull walk of hull.py visits
every vertex, so its step count is bounded below by V and (measured) above by a constant times V plus
Stern-Brocot overhead.

This script counts the vertices exactly (monotone chain over the column minima ceil(f(x))) for the
two curves of the project and compares with the prediction:
    hyperbola   y = Y/x      on [1, sqrt Y]:   V = (2Y)^{1/3} (1 + (1/6) ln(Y/4) ) ~ Y^{1/3} log Y
    inv_square  y = Y/x^2    on [1, sqrt Y]:   V = 4 (6Y)^{1/4} - O(1)            ~ Y^{1/4}
Run: python3 hull_vertices.py [EMAX]  (EMAX default 12; Y = 10^6, 10^8, ..., 10^EMAX)."""
import sys, math
from math import isqrt

def lower_hull_vertices(pts):
    h = []
    for p in pts:
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0: h.pop()
            else: break
        h.append(p)
    return len(h)

def ceil_div(a, b): return -((-a) // b)

CURVES = {
    "hyperbola":  (lambda Y, x: ceil_div(Y, x),      lambda Y: (2 * Y) ** (1 / 3) * (1 + math.log(Y / 4) / 6)),
    "inv_square": (lambda Y, x: ceil_div(Y, x * x),  lambda Y: 4 * (6 * Y) ** (1 / 4)),
}

if __name__ == "__main__":
    emax = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    for name, (fl, pred) in CURVES.items():
        prev = None
        for e in range(6, emax + 1, 2):
            Y = 10 ** e
            v = lower_hull_vertices([(x, fl(Y, x)) for x in range(1, isqrt(Y) + 1)])
            s = "" if prev is None else f"slope {math.log10(v / prev) / 2:.3f}"
            print(f"{name:10s} Y=10^{e:<2d} vertices {v:>8d}  predicted V {pred(Y):>10.0f}  ratio {v / pred(Y):.2f}  {s}", flush=True)
            prev = v
