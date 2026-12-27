"""C4: the Poisson dual length over one Farey cell, exactly. Fractions only."""
from fractions import Fraction as F
from math import isqrt, sqrt
import json, sys, random

def cell_len(Y, x0):
    """Largest t >= 1 with |Y/(x0-t) - tangent(t)| < 1, exact rationals.
       tangent(t) = Y/x0 + (Y/x0^2) t  (first-order model at x0)."""
    t = 1
    while True:
        err = F(Y, x0 - t) - (F(Y, x0) + F(Y * t, x0 * x0))
        if abs(err) >= 1:
            return t - 1
        t += 1
        if t > x0 // 2:
            return t - 1

def run(Y, n=200, seed=1):
    random.seed(seed)
    A = isqrt(Y)
    xs = sorted(random.sample(range(A // 2, A), min(n, A // 2 - 1)))
    rows = []
    for x0 in xs:
        L = cell_len(Y, x0)
        f2 = F(2 * Y, x0**3)                 # |f''(x0)|
        dual = L * f2                        # Poisson dual length over the cell
        gam = F(Y, x0**3)
        rows.append((x0, L, float(dual), float(2 * sqrt(float(gam)))))
    duals = [r[2] for r in rows]
    laws = [r[3] for r in rows]
    ratios = sorted(d / l for d, l in zip(duals, laws))
    med = ratios[len(ratios) // 2]
    return {
        "Y": Y, "cells": len(rows),
        "dual_max": max(duals), "dual_median": sorted(duals)[len(duals) // 2],
        "all_below_1": bool(max(duals) < 1),
        "median_ratio_to_2sqrt_gamma": med,
        "median_ratio_to_2Y^(-1/3)": sorted(d / (2 * Y**(-1/3)) for d in duals)[len(duals) // 2],
        "median_ratio_to_2Y^(-1/4)": sorted(d / (2 * Y**(-1/4)) for d in duals)[len(duals) // 2],
    }

if __name__ == "__main__":
    Ys = [int(a) for a in sys.argv[1:]] or [10**8, 10**10, 10**12]
    res = [run(Y) for Y in Ys]
    print(json.dumps(res, indent=1))
    tag = "heldout" if len(Ys) == 1 and Ys[0] >= 10**13 else "main"
    json.dump(res, open("cells_%s.json" % tag, "w"), indent=1)
