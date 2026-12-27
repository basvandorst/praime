"""h295 / section 340 -- diagnostics: P1's exceptions, the corrected top piece (P6),
the exact hull vertex count (P7), and P2's one failing position.

Run: (ulimit -v 1500000; timeout 900 nice /home/bas/praime/.venv/bin/python -I diag.py)
"""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h295")
from runs import floors, breaks, min_intervals, max_run_from, linear_on

res = {}


# ---------------------------------------------------------------- P1 exceptions
def p1_exceptions(Y, d):
    A = math.isqrt(Y)
    x, g = floors(Y, 2, A)
    b = breaks(g, d)
    thr = d + 2 ** d
    a, last, out = 0, len(g) - 1, []
    while a <= last:
        p = np.searchsorted(b, a, side="left")
        end = last if p >= len(b) else min(int(b[p]) + d, last)
        L = end - a + 1
        if L > thr and not linear_on(g, a, end):
            seg = g[a:end + 1]
            d2 = np.diff(seg, n=2)
            out.append({"x_start": int(x[a]), "len": int(L),
                        "gamma": round(Y / (int(x[a]) ** 2), 4),
                        "d2_distinct": sorted(set(int(v) for v in d2))[:6],
                        "d2_nonzero": int(np.count_nonzero(d2)),
                        "d3_allzero": bool(np.all(np.diff(seg, n=3) == 0)) if L >= 4 else None})
        a = end + 1
    return out


ex = {}
for Y in (10 ** 8, 10 ** 10, 10 ** 12):
    e2 = p1_exceptions(Y, 2)
    e3 = p1_exceptions(Y, 3)
    ex[str(Y)] = {
        "d2_n": len(e2), "d2_max_x_start": max([r["x_start"] for r in e2], default=None),
        "d2_max_gamma": max([r["gamma"] for r in e2], default=None),
        "d2_min_gamma": min([r["gamma"] for r in e2], default=None),
        "d2_all_d3_zero": all(r["d3_allzero"] is not False for r in e2),
        "d2_examples": e2[:4],
        "d3_n": len(e3), "d3_examples": e3[:3],
    }
res["P1_exceptions"] = ex


# ------------------------------------------------- P6 corrected: the TOP piece
def nwrap_formula(x0, l, c):
    return (((l - 1) ** 2 + c) // x0) - (c // x0) + 1


def top_piece(Y):
    """the piece whose RIGHT endpoint is A = floor(sqrt Y): this is the band's first
    piece in the tiling sense of sections 334/335 (x0 = floor(sqrt Y) is its edge)."""
    A = math.isqrt(Y)
    l = max(2, int(round((A ** 4 / Y) ** (1 / 3))))     # = Y^(1/3)
    x0 = A - l + 1
    x, g = floors(Y, x0, A)
    K2, lens2 = min_intervals(g, 2)
    K1, _ = min_intervals(g, 1)
    gam = Y / (x0 * x0)
    ng = abs(gam - round(gam))
    return {"x0": x0, "A": A, "l": l, "gamma": round(gam, 8), "norm_gamma": round(ng, 8),
            "K_true_d2": int(K2), "K_true_d1": int(K1),
            "n338_wrap_c_eq_Y_minus_x0sq": int(nwrap_formula(x0, l, Y - x0 * x0)),
            "n338_wrap_l2_over_x0": round(l * l / x0, 3),
            "ratio_true_over_338": round(K2 / nwrap_formula(x0, l, Y - x0 * x0), 5),
            "mean_run_len": round(float(np.mean(lens2)), 4),
            "max_run_len": int(max(lens2)),
            "pred_1_over_normgamma": round(1 / ng, 2) if ng > 0 else None,
            "pred_sqrt_2x0": round(math.sqrt(2 * x0), 2)}


res["P6_top_piece"] = {str(Y): top_piece(Y) for Y in (10 ** 8, 10 ** 10, 10 ** 12, 10 ** 14)}


# ----------------------------------------------------- P7 exact hull vertices
def hull_vertices_above(Y, xmax=None):
    """vertices of the convex hull of {(x,y) in Z^2_{>0} : x*y >= Y}, counted for
    x <= xmax (default A).  The region xy >= Y is convex; its lattice hull's boundary
    is the lower-left chain through the points (x, ceil(Y/x))."""
    A = math.isqrt(Y)
    xm = xmax or A
    pts = []
    for xx in range(1, xm + 1):
        pts.append((xx, -(-Y // xx)))          # ceil(Y/xx), exact integers

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    hull = []
    for p in pts:
        while len(hull) >= 2 and cross(hull[-2], hull[-1], p) <= 0:
            hull.pop()
        hull.append(p)
    return len(hull), hull[:3], hull[-3:]


hv = {}
for Y in (10 ** 8, 10 ** 10, 10 ** 12):
    n, h0, h1 = hull_vertices_above(Y)
    hv[str(Y)] = {"n_vertices_x_le_A": n, "over_Ycube": round(n / Y ** (1 / 3), 5),
                  "formula_0.4800343_Ycube": round(0.4800343 * Y ** (1 / 3), 2),
                  "first3": h0, "last3": h1}
res["P7_hull"] = hv

print(json.dumps(res, indent=1)[:7000])
json.dump(res, open("/home/bas/praime/writeup/code/study/gap/h295/diag.json", "w"), indent=1)
