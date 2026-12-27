"""h295 / section 340 -- main batch (Y = 1e8, 1e10, 1e12).  Clauses P1-P8.

Run:  (ulimit -v 1500000; timeout 900 nice /home/bas/praime/.venv/bin/python -I main.py)
"""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h295")
from runs import floors, breaks, min_intervals, max_run_from, linear_on

SEED = 340291
rng = np.random.default_rng(SEED)
C_D = {1: 0.2903, 2: 0.1814, 3: 0.1079}
V_CONST = 0.4800343          # hull vertex constant, sections 1-140


def norm_int(u):
    return abs(u - round(u))


def band_counts(Y, degrees=(0, 1, 2, 3)):
    """exact K_d(Y) over the whole band x in [2, A], plus P1's linearity audit."""
    A = math.isqrt(Y)
    x, g = floors(Y, 2, A)
    out = {}
    for d in degrees:
        K, lens = min_intervals(g, d)
        out[d] = {"K": int(K), "n_runs": len(lens),
                  "mean_len": round(float(np.mean(lens)), 4),
                  "max_len": int(max(lens))}
    # ---- P1: every long run at d=1,2,3 must be linear (D^2 == 0) -----------------
    p1 = {}
    for d in (1, 2, 3):
        thr = d + 2 ** d
        b = breaks(g, d)
        a, nlong, nbad, worst = 0, 0, 0, 0
        last = len(g) - 1
        while a <= last:
            p = np.searchsorted(b, a, side="left")
            end = last if p >= len(b) else min(int(b[p]) + d, last)
            L = end - a + 1
            if L > thr:
                nlong += 1
                if not linear_on(g, a, end):
                    nbad += 1
                    worst = max(worst, L)
            a = end + 1
        p1[d] = {"threshold": thr, "n_runs_over_threshold": nlong,
                 "n_nonlinear": nbad, "worst_nonlinear_len": worst}
    return A, out, p1


def p2_generic(Y, n_pos=12):
    """P2: at generic x (||gamma|| away from Z), is Lambda_d <= max(d+2^d, 1+1/||gamma||)?"""
    A = math.isqrt(Y)
    lo = max(4, A // 8)
    rows, ok = [], {1: 0, 2: 0, 3: 0}
    tries = 0
    chosen = []
    while len(chosen) < n_pos and tries < 20000:
        tries += 1
        xc = int(rng.integers(lo, A - 1))
        if norm_int(Y / (xc * xc)) > 0.05:
            chosen.append(xc)
    for xc in chosen:
        hi = min(A, xc + 4000)
        x, g = floors(Y, xc, hi)
        gam = Y / (xc * xc)
        ng = norm_int(gam)
        row = {"x0": xc, "gamma": round(gam, 5), "norm_gamma": round(ng, 5),
               "bound_linear": round(1 + 1 / ng, 2)}
        for d in (1, 2, 3):
            L = max_run_from(g, d, 0)
            bound = max(d + 2 ** d, 1 + 1 / ng)
            row[f"L{d}"] = int(L)
            row[f"ok{d}"] = bool(L <= bound + 1e-9)
            ok[d] += row[f"ok{d}"]
        rows.append(row)
    return {"positions": rows,
            "frac_ok": {d: round(ok[d] / max(1, len(chosen)), 4) for d in (1, 2, 3)}}


def nwrap_formula(x0, l, c):
    """section 338 / h289 wrap2.py, verbatim."""
    return (((l - 1) ** 2 + c) // x0) - (c // x0) + 1


def piece_compare(Y, frac):
    """P5/P6: true minimum degree-2 interval count on a piece, against 338's l^2/x0."""
    A = math.isqrt(Y)
    x0 = A if frac >= 1.0 else int(round(frac * A))
    l = max(2, int(round((x0 ** 4 / Y) ** (1 / 3))))
    if x0 + l - 1 > A:
        l = A - x0 + 1
    x, g = floors(Y, x0, x0 + l - 1)
    K2, lens2 = min_intervals(g, 2)
    K1, _ = min_intervals(g, 1)
    c = Y - x0 * x0
    nw = nwrap_formula(x0, l, c)
    gam = Y / (x0 * x0)
    return {"x0": x0, "l": l, "gamma": round(gam, 6),
            "norm_gamma": round(norm_int(gam), 6),
            "K_true_d2": int(K2), "K_true_d1": int(K1),
            "n338_wrap": int(nw),
            "ratio_true_over_338": round(K2 / nw, 5),
            "mean_run_len_d2": round(float(np.mean(lens2)), 4),
            "pred_l_times_normgamma": round(l * norm_int(gam), 2),
            "pred_sqrt_2x0": round(math.sqrt(2 * x0), 2)}


def hull_vertices(Y):
    """exact count of vertices of the upper hull of {(x, floor(Y/x)) : 1<=x<=A}."""
    A = math.isqrt(Y)
    pts = [(int(xx), int(Y // xx)) for xx in range(1, A + 1)]

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    hull = []
    for p in pts:
        while len(hull) >= 2 and cross(hull[-2], hull[-1], p) >= 0:
            hull.pop()
        hull.append(p)
    return len(hull)


def main():
    res = {"seed": SEED, "scales": {}}
    for Y in (10 ** 8, 10 ** 10, 10 ** 12):
        A, bc, p1 = band_counts(Y)
        rt = Y ** 0.5
        cube = Y ** (1 / 3)
        ent = {"Y": Y, "A": A, "sqrtY": rt, "Y^(1/3)": cube,
               "band": {str(d): bc[d] for d in bc},
               "K_over_sqrtY": {str(d): round(bc[d]["K"] / rt, 6) for d in bc},
               "K_over_Ycube": {str(d): round(bc[d]["K"] / cube, 4) for d in bc},
               "P1_linearity": {str(d): p1[d] for d in p1},
               "P2": p2_generic(Y),
               "P5_generic_piece": piece_compare(Y, 0.6),
               "P6_first_piece": piece_compare(Y, 1.0)}
        ent["V_formula"] = V_CONST * cube
        ent["V_exact_upper_hull"] = hull_vertices(Y)
        ent["P7_K1_over_V"] = round(bc[1]["K"] / (V_CONST * cube), 4)
        ent["P8_K3_over_K1"] = round(bc[3]["K"] / bc[1]["K"], 5)
        res["scales"][str(Y)] = ent
        print(f"Y={Y:.0e} A={A} K0={bc[0]['K']} K1={bc[1]['K']} K2={bc[2]['K']} "
              f"K3={bc[3]['K']} K1/sqrtY={bc[1]['K']/rt:.4f} K1/Y^(1/3)={bc[1]['K']/cube:.2f}")
    # exponents
    ys = [10 ** 8, 10 ** 10, 10 ** 12]
    exps = {}
    for d in (0, 1, 2, 3):
        e = []
        for i in range(len(ys) - 1):
            k1 = res["scales"][str(ys[i])]["band"][str(d)]["K"]
            k2 = res["scales"][str(ys[i + 1])]["band"][str(d)]["K"]
            e.append(round(math.log(k2 / k1) / math.log(ys[i + 1] / ys[i]), 5))
        exps[str(d)] = e
    res["P3_exponents"] = exps
    res["C_d_predicted"] = C_D
    print("exponents:", json.dumps(exps))
    json.dump(res, open("/home/bas/praime/writeup/code/study/gap/h295/main.json", "w"), indent=1)


if __name__ == "__main__":
    main()
