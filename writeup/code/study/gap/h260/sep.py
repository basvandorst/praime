"""Idea 37, the decisive test: least bandwidth to SEPARATE the window decision,
against least bandwidth to RESOLVE the staircase (section 302's LP).

A real trigonometric polynomial of degree T on a window of L integers is asked to satisfy
F >= +1 on {y : (y,y+h] holds a prime} and F <= -1 elsewhere.  Exact LP feasibility
(scipy/HiGHS); T found by bisection.  Also: one-sided vs two-sided approximation at fixed T.
"""
import json, math
import numpy as np
from scipy.optimize import linprog


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.flatnonzero(s)


def design(L, T):
    """Rows of the trig-polynomial design matrix on L equally spaced points."""
    t = 2 * np.pi * np.arange(L) / L
    cols = [np.ones(L)]
    for k in range(1, T + 1):
        cols.append(np.cos(k * t)); cols.append(np.sin(k * t))
    return np.column_stack(cols)


def separable(dec, T):
    """Is there a degree-T real trig polynomial with F>=1 on dec==1 and F<=-1 on dec==0?"""
    L = len(dec)
    A = design(L, T)
    sign = np.where(dec, -1.0, 1.0)          # -F <= -1 on ones; F <= -1 on zeros
    A_ub = sign[:, None] * A
    b_ub = -np.ones(L)
    n = A.shape[1]
    r = linprog(np.zeros(n), A_ub=A_ub, b_ub=b_ub,
                bounds=[(-1e6, 1e6)] * n, method="highs")
    return bool(r.status == 0 and r.success)


def least_T(dec, hi=None):
    L = len(dec)
    hi = hi or L // 2
    if not separable(dec, hi):
        return None
    lo = 0
    if separable(dec, 0):
        return 0
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if separable(dec, mid):
            hi = mid
        else:
            lo = mid
    return hi


def dec_vector(start, L, h, pr):
    """Dec_h(y) for y = start .. start+L-1, exact from the prime list."""
    ps = set(int(p) for p in pr)
    return np.array([any((y + j) in ps for j in range(1, h + 1)) for y in range(start, start + L)])


def runs_of(dec):
    """Number of maximal zero-runs."""
    d = np.concatenate(([True], dec, [True]))
    return int(np.count_nonzero((~d[1:-1]) & (d[:-2])))


def onesided_vs_twosided(dec, T):
    """At fixed bandwidth T: min sup|F-chi| (two-sided) vs min sup(F-chi), F>=chi (majorant)."""
    L = len(dec); A = design(L, T); chi = dec.astype(float)
    n = A.shape[1]
    # two-sided: min e s.t. -e <= F-chi <= e
    c = np.zeros(n + 1); c[-1] = 1
    A_ub = np.vstack([np.column_stack([A, -np.ones(L)]), np.column_stack([-A, -np.ones(L)])])
    b_ub = np.concatenate([chi, -chi])
    r1 = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(-1e6, 1e6)] * n + [(0, 1e6)], method="highs")
    # majorant: min e s.t. chi <= F <= chi + e
    A_ub2 = np.vstack([np.column_stack([-A, np.zeros(L)]), np.column_stack([A, -np.ones(L)])])
    b_ub2 = np.concatenate([-chi, chi])
    r2 = linprog(c, A_ub=A_ub2, b_ub=b_ub2, bounds=[(-1e6, 1e6)] * n + [(0, 1e6)], method="highs")
    return (float(r1.x[-1]) if r1.success else None, float(r2.x[-1]) if r2.success else None)


if __name__ == "__main__":
    pr = primes_upto(60000)
    out = {"separation": [], "onesided": []}
    for (start, L, h) in [(10000, 120, 1), (10000, 120, 2), (10000, 120, 4),
                          (10000, 240, 4), (10000, 240, 8), (40000, 240, 8),
                          (10000, 360, 8), (10000, 360, 16)]:
        dec = dec_vector(start, L, h, pr)
        R = runs_of(dec)
        T = least_T(dec)
        row = {"start": start, "L": L, "h": h, "zero_runs": R, "ones": int(dec.sum()),
               "least_T": T, "T_over_runs": (T / R) if (T is not None and R) else None}
        out["separation"].append(row)
        print("start=%d L=%d h=%-2d  zero-runs=%-4d least T=%-4s  T/runs=%s"
              % (start, L, h, R, T, ("%.3f" % row["T_over_runs"]) if row["T_over_runs"] else "-"))
    dec = dec_vector(10000, 120, 2, pr)
    for T in (10, 20, 30, 40):
        a, b = onesided_vs_twosided(dec, T)
        out["onesided"].append({"T": T, "two_sided": a, "majorant": b,
                                "ratio": (b / a) if (a and b) else None})
        print("T=%-3d two-sided sup err=%.5f   majorant sup err=%.5f   ratio=%.3f" % (T, a, b, b / a))
    json.dump(out, open("sep.json", "w"), indent=1)
