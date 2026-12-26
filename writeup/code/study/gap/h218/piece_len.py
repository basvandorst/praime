"""P2, P3: the longest stretch on which a degree-d polynomial reproduces floor(Y/t) pointwise.

Exact predicate by linear programming: a degree-d real P with floor(P(t)) = floor(Y/t) for all
integers t in [x0, x0+L) exists iff the LP
    max eps  s.t.  m_t + eps <= P(t) <= m_t + 1 - eps   (t = x0 .. x0+L-1)
has optimum eps* > 0.  P is written in the Chebyshev basis on the interval, so the matrix entries
lie in [-1, 1]; the right-hand sides m_t = Y // t are exact integers below 2^53.

Monotone in L (restriction of a matching polynomial still matches), so bisection is valid.
"""
import json
import math
import sys

import numpy as np
from scipy.optimize import linprog

TOL = 1e-9


def feasible(Y, x0, L, d):
    """Is there a degree-<=d real polynomial with floor(P(t)) = Y//t on [x0, x0+L)?"""
    if L <= d + 1:
        return True  # interpolation through <= d+1 points is free
    t = np.arange(x0, x0 + L, dtype=np.int64)
    m = (Y // t).astype(np.float64)
    tau = 2.0 * (t - x0) / (L - 1) - 1.0
    # Chebyshev basis values
    B = np.empty((L, d + 1))
    B[:, 0] = 1.0
    if d >= 1:
        B[:, 1] = tau
    for k in range(2, d + 1):
        B[:, k] = 2 * tau * B[:, k - 1] - B[:, k - 2]
    # variables: c_0..c_d, eps ;  minimise -eps
    nv = d + 2
    c = np.zeros(nv)
    c[-1] = -1.0
    A = np.zeros((2 * L, nv))
    b = np.zeros(2 * L)
    # -(P) + eps <= -m   ->  P >= m + eps
    A[:L, :d + 1] = -B
    A[:L, -1] = 1.0
    b[:L] = -m
    #  (P) + eps <= m+1  ->  P <= m + 1 - eps
    A[L:, :d + 1] = B
    A[L:, -1] = 1.0
    b[L:] = m + 1.0
    bounds = [(None, None)] * (d + 1) + [(0.0, 0.5)]
    res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method="highs")
    if not res.success:
        return False
    return (-res.fun) > TOL


def longest(Y, x0, d, cap):
    """Longest L with feasible(Y, x0, L, d), by doubling then bisection. Returns (L, censored)."""
    lo = d + 1
    hi = d + 2
    while hi <= cap and feasible(Y, x0, hi, d):
        lo = hi
        hi *= 2
    if hi > cap:
        if feasible(Y, x0, cap, d):
            return cap, True
        hi = cap
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if feasible(Y, x0, mid, d):
            lo = mid
        else:
            hi = mid
    return lo, False


def ell(Y, x, d):
    return (x ** (d + 2) / Y) ** (1.0 / (d + 1))


def C_d(d):
    return ((4 * (d + 1)) ** (d + 1) / math.factorial(d + 1)) ** (1.0 / (d + 1))


def xstar(Y, d):
    return (math.factorial(d + 1) / 2 ** (d + 1)) ** (1.0 / (d + 2)) * Y ** (1.0 / (d + 2))


def main():
    rng = np.random.default_rng(20261226)
    out = {"P2": {}, "P3": {}}
    Ys = [int(1e8) + int(rng.integers(0, 1e6)), int(1e10) + int(rng.integers(0, 1e8))]
    for Y in Ys:
        A = int(math.isqrt(Y))
        for d in (1, 2, 3):
            xs = np.unique(np.geomspace(max(4, int(0.5 * xstar(Y, d))), A // 3, 14).astype(np.int64))
            rows = []
            for x0 in xs:
                cap = min(40000, int(20 * max(2.0, ell(Y, float(x0), d))) + 8)
                L, cens = longest(Y, int(x0), d, cap)
                e = ell(Y, float(x0 + L), d)  # right endpoint, as in the lemma
                rows.append({"x": int(x0), "L": int(L), "ell_right": round(e, 3),
                             "ratio": round(L / e, 4), "censored": bool(cens)})
            good = [r for r in rows if not r["censored"]]
            ratios = sorted(r["ratio"] for r in good)
            # the lemma is length <= max(2(d+1), C_d * ell_right); L <= d+1 is free
            viol = [r for r in good
                    if r["L"] > max(2 * (d + 1), C_d(d) * r["ell_right"]) + 1e-9]
            # tightness only where the non-trivial branch binds
            nontriv = sorted(r["ratio"] for r in good
                             if C_d(d) * r["ell_right"] >= 2 * (d + 1))
            out["P2"][f"Y={Y},d={d}"] = {
                "C_d": round(C_d(d), 4),
                "max_ratio": max(ratios) if ratios else None,
                "median_ratio": ratios[len(ratios) // 2] if ratios else None,
                "min_ratio": min(ratios) if ratios else None,
                "violations_of_lemma_max_form": len(viol),
                "violations_of_registered_bare_C_d": sum(1 for r in ratios if r > C_d(d)),
                "nontrivial_branch": {
                    "n": len(nontriv),
                    "max": max(nontriv) if nontriv else None,
                    "median": nontriv[len(nontriv) // 2] if nontriv else None,
                    "min": min(nontriv) if nontriv else None},
                "n_uncensored": len(good), "rows": rows}
            print(f"Y={Y} d={d} C_d={C_d(d):.3f} "
                  f"ratios min/med/max="
                  f"{min(ratios) if ratios else -1:.2f}/"
                  f"{ratios[len(ratios)//2] if ratios else -1:.2f}/"
                  f"{max(ratios) if ratios else -1:.2f} "
                  f"viol={sum(1 for r in ratios if r > C_d(d))}", flush=True)

            # P3: threshold -- no stretch of length d+2 below xstar
            xs_t = np.unique(np.linspace(max(2, int(xstar(Y, d) / 8)),
                                         int(4 * xstar(Y, d)), 60).astype(np.int64))
            below = [int(x) for x in xs_t if x + d + 1 < xstar(Y, d)
                     and feasible(Y, int(x), d + 2, d)]
            above = [int(x) for x in xs_t if x > xstar(Y, d) and feasible(Y, int(x), d + 2, d)]
            out["P3"][f"Y={Y},d={d}"] = {
                "xstar": round(xstar(Y, d), 2),
                "violations_below": below,
                "n_tested_below": int(sum(1 for x in xs_t if x + d + 1 < xstar(Y, d))),
                "first_success_above": (min(above) if above else None),
                "ratio_first_success_to_xstar":
                    (round(min(above) / xstar(Y, d), 3) if above else None)}
            print(f"   P3 xstar={xstar(Y,d):.1f} violations_below={len(below)} "
                  f"first_above={min(above) if above else None}", flush=True)
    with open("piece_len.json", "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
