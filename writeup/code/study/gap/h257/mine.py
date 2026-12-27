#!/usr/bin/env python3
"""h257 / idea 33: shell occupancy over Farey cells, and batch emptiness certificates.

Everything that decides emptiness is exact integer arithmetic.
  shell column x  <=>  the least multiple of x above Y lies in (Y, Y+h]
                  <=>  s = (-Y) mod x  satisfies (s if s > 0 else x) <= h
  tangent at the block foot x0:  Y/(x0 - 0 + ... ) ->  L(t) = Y*(x0 - t)/x0^2,
  so {L(t)} = (Y*(x0-t) mod x0^2)/x0^2  is exact.
"""
import json
import math
import sys
from fractions import Fraction

import numpy as np


def cells(Y, z, A):
    """Tile (z, A] by Farey cells: ell(x) = floor(sqrt(x^3/Y)) = floor(gamma^(-1/2))."""
    out = []
    x = z + 1
    while x <= A:
        ell = math.isqrt(x * x * x // Y) if x * x * x >= Y else 1
        if ell < 1:
            ell = 1
        if x + ell - 1 > A:
            ell = A - x + 1
        out.append((x, ell))
        x += ell
    return out


def shell_mask(Y, lo, hi, h):
    """Exact boolean array over columns [lo, hi] (int64 exact for Y <= 9.2e18)."""
    xs = np.arange(lo, hi + 1, dtype=np.int64)
    s = (-Y) % xs                      # 0 when x | Y
    eff = np.where(s > 0, s, xs)       # distance to the least multiple ABOVE Y
    return xs, eff <= h


def certify_block(Y, x0, T, h):
    """Single-tangent certificate of emptiness over x in [x0, x0+T).

    True Y/x = L(t) + err(t), 0 <= err(t) <= E = Y*T^2/(x0^2*(x0+T)).
    Shell needs {Y/x} >= 1 - h/x, so a shell point forces
        {L(t)} in [1 - delta - E, 1) u [0, E),  delta = h/x0 (the largest in the block).
    Certified empty iff no t in [0,T) lands in that set.  All comparisons integer.
    """
    Q = x0 * x0
    W = x0 + T
    # thresholds scaled by Q*W
    lowfence = Y * T * T                      # Q*E*W
    highfence = Q * W - h * x0 * W - Y * T * T  # Q*W*(1 - delta - E)
    base = (Y * x0) % Q
    step = Y % Q
    f = base
    for t in range(T):
        fw = f * W
        if fw >= highfence or fw < lowfence:
            return False
        f -= step
        if f < 0:
            f += Q
    return True


def run(Y, tag, Bs=(1, 2, 3, 4, 8), verbose=True):
    A = math.isqrt(Y)
    z = math.ceil(Y ** (1.0 / 3.0))
    while z * z * z < Y:
        z += 1
    lnY = math.log(Y)
    res = {"Y": Y, "A": A, "z": z, "lnY": lnY}
    cs = cells(Y, z, A)
    res["n_cells"] = len(cs)
    res["n_cells_pred"] = 2 * (Y ** (1 / 3) - Y ** (1 / 4))

    for name, h in (("h1", math.ceil(lnY)), ("h2", math.ceil(lnY * lnY))):
        xs, mask = shell_mask(Y, z + 1, A, h)
        npts = int(mask.sum())
        off = z + 1
        occ = np.zeros(len(cs), dtype=np.int64)
        for i, (x0, ell) in enumerate(cs):
            occ[i] = mask[x0 - off: x0 - off + ell].sum()
        nonempty = int((occ > 0).sum())
        spred = h * math.log(A / z)
        d = {
            "h": h, "shell_points": npts, "S_pred": spred,
            "ratio_C1": npts / spred if spred else None,
            "nonempty_cells": nonempty,
            "nonempty_over_points": nonempty / npts if npts else None,
            "nonempty_fraction_of_cells": nonempty / len(cs),
            "max_per_cell": int(occ.max()),
        }
        res[name] = d
        if verbose:
            print("  %s h=%-5d shell=%-7d S_pred=%-9.1f ratio=%.3f  nonempty=%-6d "
                  "(%.4f of cells, %.3f of points) max/cell=%d"
                  % (name, h, npts, spred, d["ratio_C1"], nonempty,
                     d["nonempty_fraction_of_cells"], d["nonempty_over_points"],
                     d["max_per_cell"]))

    # ---- certificates, at h1 (the gap scale Theorem W uses) ----
    h = math.ceil(lnY)
    xs, mask = shell_mask(Y, z + 1, A, h)
    off = z + 1
    cert = {}
    for B in Bs:
        tot = emptyb = certified = falsepos = 0
        for i in range(0, len(cs) - B + 1, B):
            x0 = cs[i][0]
            T = cs[i + B - 1][0] + cs[i + B - 1][1] - x0
            if x0 + T - 1 > A:
                continue
            tot += 1
            isempty = not bool(mask[x0 - off: x0 - off + T].any())
            ok = certify_block(Y, x0, T, h)
            if isempty:
                emptyb += 1
                if ok:
                    certified += 1
            elif ok:
                falsepos += 1
        cert[str(B)] = {
            "blocks": tot, "empty": emptyb, "certified": certified,
            "false_pos": falsepos,
            "certified_frac_of_empty": certified / emptyb if emptyb else None,
            "E_periods_pred": B * B / 2.0,
        }
        if verbose:
            print("  cert B=%-2d blocks=%-7d empty=%-7d certified=%-7d (%.4f of empty) "
                  "false_pos=%d   E(B)~%.1f periods"
                  % (B, tot, emptyb, certified,
                     cert[str(B)]["certified_frac_of_empty"] or 0.0, falsepos, B * B / 2))
    res["certificates"] = cert

    # ---- C5: is the foot phase smooth across cells? ----
    ds = []
    for i in range(len(cs) - 1):
        x1, x2 = cs[i][0], cs[i + 1][0]
        a1 = Fraction(Y % x1, x1)
        a2 = Fraction(Y % x2, x2)
        dd = (a2 - a1) % 1
        ds.append(float(min(dd, 1 - dd)))
    ds = np.array(ds)
    res["C5"] = {
        "n": len(ds), "median_dist_to_0": float(np.median(ds)),
        "mean": float(ds.mean()),
        "frac_below_0.05": float((ds < 0.05).mean()),
        "frac_below_0.15": float((ds < 0.15).mean()),
    }
    if verbose:
        print("  C5 phase increment: median dist to 0 = %.4f (uniform would be 0.25), "
              "mean %.4f, frac<0.05 = %.4f"
              % (res["C5"]["median_dist_to_0"], res["C5"]["mean"],
                 res["C5"]["frac_below_0.05"]))
    json.dump(res, open("%s.json" % tag, "w"), indent=1)
    return res


if __name__ == "__main__":
    for e in [int(a) for a in sys.argv[1:]] or [8, 10, 12]:
        Y = 10 ** e
        print("Y = 1e%d" % e)
        run(Y, "main_%d" % e)
