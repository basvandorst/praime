"""h222 V4 (exploratory, not registered): does a degree-2 piece of the ladder ever contain a FULL
period of its quadratic coefficient?

The full-period identity (P2) needs the sum taken over a complete residue system mod q, where q is
the denominator of the quadratic coefficient alpha = a/q actually used.  The algorithm may use any
real polynomial that matches floor(Y/t) pointwise on the piece, so the question is the least q for
which some a/q is feasible.  Feasibility in the remaining coefficients (beta, gamma) is a 2-variable
LP: target_k <= alpha k^2 + beta k + gamma <= target_k + 1 - eps for every k in the piece.
"""
import json
import sys

import numpy as np
from scipy.optimize import linprog


def feasible(alpha, target, ell, eps=1e-7):
    k = np.arange(ell, dtype=np.float64)
    base = alpha * k * k
    lo = target - base            # beta*k + gamma >= lo
    hi = target + 1.0 - eps - base  # beta*k + gamma <= hi
    A = np.vstack([np.column_stack([k, np.ones(ell)]),
                   np.column_stack([-k, -np.ones(ell)])])
    b = np.concatenate([hi, -lo])
    res = linprog(c=[0.0, 0.0], A_ub=A, b_ub=b,
                  bounds=[(None, None), (None, None)], method="highs")
    return bool(res.status == 0)


def least_denominator(Y, x0, qmax_mult=8):
    ell = max(4, int(round((x0 ** 4 / Y) ** (1 / 3))))
    xs = np.arange(x0, x0 + ell, dtype=np.int64)
    target = np.array([Y // int(t) for t in xs], dtype=np.float64)
    alpha0 = Y / x0 ** 3
    tol = 3.0 / ell ** 2
    qmax = qmax_mult * ell
    for q in range(1, qmax + 1):
        a_lo = int(np.floor(q * (alpha0 - tol)))
        a_hi = int(np.ceil(q * (alpha0 + tol)))
        for a in range(a_lo, a_hi + 1):
            if a < 0:
                continue
            if feasible(a / q, target, ell):
                return {"Y": Y, "x0": x0, "ell": ell, "least_q": q, "a": a,
                        "q_over_ell": round(q / ell, 3), "alpha0": alpha0,
                        "alpha_used": a / q, "qmax_searched": qmax}
    return {"Y": Y, "x0": x0, "ell": ell, "least_q": None, "q_over_ell": None,
            "alpha0": alpha0, "qmax_searched": qmax}


def main():
    rows = []
    for Y, x0 in ((10 ** 8, 1000), (10 ** 8, 3000), (10 ** 8, 6000),
                  (10 ** 10, 12000), (10 ** 10, 30000)):
        r = least_denominator(Y, x0)
        rows.append(r)
        print(r)
    out = {"rows": rows,
           "note": "least_q is the smallest denominator of a feasible quadratic coefficient; "
                   "a full period fits in the piece iff least_q <= ell"}
    with open("v4.json", "w") as f:
        json.dump(out, f, indent=1)
    ok = [r for r in rows if r["least_q"]]
    if ok:
        print("q/ell:", [r["q_over_ell"] for r in ok])
    return 0


if __name__ == "__main__":
    sys.exit(main())
