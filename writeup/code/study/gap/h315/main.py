"""h315 main: Delta against its kernel representation.

    Delta = -(4/pi) sum_{m>=1} sin^2(pi m/M)/m * Im U_m,   U_m = sum_{t<l} e(m r_t / D).

Measures, per piece: Delta exactly; |S|; the harmonics U_m up to H_max; the partial sums
S(H); H_min (smallest grid H with |S(H')-Delta| < 1/2 for all grid H' >= H); the
Erdos-Turan-type bound B_ET(H) = l/H + (4/pi) sum_{m<=H} sin^2(pi m/M)/m |U_m|.
"""
import json
import math
import random
import sys

import numpy as np

import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import piece, Mop, delta_exact, band_x0

NPIECE = 20
HMULT = 20            # H_max = HMULT * l
GRIDPTS = 26          # geometric grid of H


def harmonics(l, D, r, Hmax):
    """U_m for m = 1..Hmax by the recurrence w <- w*z, z_t = e(r_t/D).

    Returns a complex array of length Hmax (index m-1).  Precision is checked
    against exact recomputation at selected m by check_harm().
    """
    frac = np.array([rt / D for rt in r], dtype=np.float64)
    z = np.exp(2j * np.pi * frac)
    w = np.ones(l, dtype=np.complex128)
    U = np.empty(Hmax, dtype=np.complex128)
    for i in range(Hmax):
        w *= z
        U[i] = w.sum()
    return U


def check_harm(l, D, r, U, ms):
    """Exact-integer recomputation of U_m at a few m: phase = ((m*r_t) mod D)/D."""
    worst = 0.0
    for m in ms:
        if m > len(U):
            continue
        s = 0j
        for rt in r:
            p = (m * rt) % D / D
            s += complex(math.cos(2 * math.pi * p), math.sin(2 * math.pi * p))
        worst = max(worst, abs(s - U[m - 1]))
    return worst


def run_piece(Y, x0):
    pc = piece(Y, x0)
    if pc is None:
        return None
    l, D, r = pc
    M = Mop(l)
    Delta, Ssize, inter, nint = delta_exact(l, D, r, M)

    Hmax = HMULT * l
    U = harmonics(l, D, r, Hmax)
    werr = check_harm(l, D, r, U, [1, 2, 7, M, Hmax // 2, Hmax])

    m = np.arange(1, Hmax + 1, dtype=np.float64)
    coef = np.sin(np.pi * m / M) ** 2 / m
    terms = -(4.0 / np.pi) * coef * U.imag
    partial = np.cumsum(terms)
    absterms = (4.0 / np.pi) * coef * np.abs(U)
    absum = np.cumsum(absterms)

    grid = sorted(set(int(round(Hmax ** (k / (GRIDPTS - 1.0)))) for k in range(GRIDPTS)))
    grid = [g for g in grid if 1 <= g <= Hmax]
    err = {g: abs(partial[g - 1] - Delta) for g in grid}

    # H_min: smallest grid H with err < 1/2 at H and at every larger grid point
    Hmin = None
    for i, g in enumerate(grid):
        if all(err[h] < 0.5 for h in grid[i:]):
            Hmin = g
            break

    # Erdos-Turan-type bound, minimised over the grid
    bet = {g: l / g + absum[g - 1] for g in grid}
    bopt = min(bet.values())

    mm = min(M, Hmax)
    um = np.abs(U[:mm]) / math.sqrt(l)
    half = mm // 2
    ratio = (float(np.median(um[half:])) / float(np.median(um[:half]))
             if half > 0 and float(np.median(um[:half])) > 0 else None)

    return {
        "x0": x0, "l": l, "M": M, "Delta": Delta, "S": Ssize, "inter": inter, "nint": nint,
        "harm_check": werr,
        "err_grid": {str(g): err[g] for g in grid},
        "Hmin": Hmin, "Hmin_over_l": (Hmin / l if Hmin else None),
        "B_opt": bopt, "B_over_Delta": (bopt / abs(Delta) if Delta != 0 else None),
        "Um_med": float(np.median(um)), "Um_ratio": ratio,
    }


def run_scale(Y, seed, npiece=NPIECE):
    rng = random.Random(seed)
    xs = band_x0(Y, npiece, rng)
    out = []
    for x0 in xs:
        res = run_piece(Y, x0)
        if res:
            out.append(res)
    return out


def summarise(rows, Y):
    med = lambda v: float(np.median(v)) if v else None
    ls = [r["l"] for r in rows]
    good = [r for r in rows if r["nint"] == 0]
    return {
        "Y": Y, "n": len(rows), "n_nint0": len(good),
        "l_med": med(ls), "l_min": min(ls), "l_max": max(ls),
        "inter_total": sum(r["inter"] for r in rows),
        "S_over_l_med": med([r["S"] / r["l"] for r in rows]),
        "S_over_l_pred": med([1.0 / (2 * math.sqrt(r["l"])) for r in rows]),
        "absDelta_over_sqrtS_med": med([abs(r["Delta"]) / math.sqrt(r["S"])
                                        for r in rows if r["S"] > 0]),
        "harm_check_worst": max(r["harm_check"] for r in rows),
        "Hmin_med": med([r["Hmin"] for r in good if r["Hmin"]]),
        "Hmin_over_l_med": med([r["Hmin_over_l"] for r in good if r["Hmin"]]),
        "Hmin_none": sum(1 for r in good if r["Hmin"] is None),
        "B_over_Delta_med": med([r["B_over_Delta"] for r in rows if r["B_over_Delta"]]),
        "Um_med": med([r["Um_med"] for r in rows]),
        "Um_ratio_med": med([r["Um_ratio"] for r in rows if r["Um_ratio"]]),
    }


if __name__ == "__main__":
    Ys = [int(a) for a in sys.argv[1:]] or [10 ** 6, 10 ** 7, 10 ** 8]
    tag = sys.argv[0]
    allrows, summ = {}, []
    for Y in Ys:
        rows = run_scale(Y, 20261227 + Y % 1000)
        allrows[str(Y)] = rows
        s = summarise(rows, Y)
        summ.append(s)
        print(json.dumps(s, indent=1))
    json.dump({"summary": summ, "rows": allrows},
              open("main.json" if len(Ys) > 1 else "one.json", "w"), indent=1)
