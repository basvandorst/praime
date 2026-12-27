"""h267 / idea 44: what does a RANDOM choice inside the computation actually buy?

The one choice the architecture really makes is the cut point x0 of a degree-2 piece
(section 286). Two questions, measured:
  (a) at a divisor-aligned x0 (x0 | Y) the harmonic route never resolves (deficit 1/2 per
      integer point, section 286 item 3) -- so there IS a bad set, and it is thin;
  (b) at random x0 the cost M_stable has a heavy tail (section 286: max/median 12.0, 17.7,
      66.0), so a random draw buys the MEDIAN instead of the tail maximum.

Psi is computed exactly: P(t) = N_t/D with N_t = Y(x0^2 - x0 t + t^2), D = x0^3, so
Psi = (1/D) sum_t (N_t mod D) - ell/2. Harmonics use the exact integer reduction
(m*(N_t mod D)) mod D before any float, so no precision is lost in the phase.
"""
import json
import math
import random

import numpy as np


def piece(Y, x0):
    """N_t = Y(x0^2 - x0 t + t^2) reaches 1e20 at Y = 1e10, past int64, so the residues are
    built with Python integers and only then put in an int64 array (rem < D = x0^3 <= 1e15)."""
    ell = int(round((x0 ** 4 / Y) ** (1.0 / 3.0)))
    D = x0 ** 3
    rem = np.array([(Y * (x0 * x0 - x0 * t + t * t)) % D for t in range(ell)], dtype=np.int64)
    Psi = float(np.sum(rem.astype(np.float64) / D)) - ell / 2.0
    return ell, D, rem, Psi


def mstable(Y, x0, capf=4.0):
    ell, D, rem, Psi = piece(Y, x0)
    cap = max(16, int(capf * ell))
    part = 0.0
    devs = np.empty(cap + 1)
    devs[0] = abs(0.0 - Psi)
    ph = np.zeros_like(rem)                     # ph = (m*rem) mod D, built by addition only
    for m in range(1, cap + 1):
        ph += rem
        ph -= D * (ph >= D)                     # exact, no product ever exceeds 2*10^15
        part += -float(np.sum(np.sin(2.0 * math.pi * (ph.astype(np.float64) / D)))) / (math.pi * m)
        devs[m] = abs(part - Psi)
    # least M beyond which |Psi_M - Psi| < 1/2 for every larger M up to the cap
    ok = devs < 0.5
    ms = None
    for M in range(cap, -1, -1):
        if not ok[M]:
            ms = M + 1 if M + 1 <= cap else None
            break
    else:
        ms = 0
    return dict(ell=ell, Mstable=ms, mindev=float(devs.min()), lastdev=float(devs[cap]), cap=cap)


def run(Y, n, seed):
    A = math.isqrt(Y)
    rnd = random.Random(seed)
    # (a) divisor-aligned cut points in the top block
    divs = [d for d in range(A // 2 + 1, A + 1) if Y % d == 0]
    rows_div = [dict(x0=d, **mstable(Y, d)) for d in divs[:4]]
    # (b) random cut points in the same block
    rows_rand = []
    while len(rows_rand) < n:
        x0 = rnd.randrange(A // 2 + 1, A + 1)
        if Y % x0 == 0:
            continue
        rows_rand.append(dict(x0=x0, **mstable(Y, x0)))
    return divs, rows_div, rows_rand


if __name__ == "__main__":
    out = {}
    for Y, n, seed in [(10 ** 8, 40, 21), (10 ** 10, 24, 22)]:
        A = math.isqrt(Y)
        divs, rd, rr = run(Y, n, seed)
        res = [z["Mstable"] for z in rr if z["Mstable"] is not None]
        unres = sum(1 for z in rr if z["Mstable"] is None)
        rat = [z["Mstable"] / z["ell"] for z in rr if z["Mstable"] is not None]
        out[str(Y)] = dict(
            A=A, n_div_in_block=len(divs), p_div=len(divs) / (A - A // 2),
            div_mindev=[z["mindev"] for z in rd],
            n_random=n, n_unresolved=unres,
            M_med=float(np.median(res)), M_max=max(res), M_min=min(res),
            tail_factor=max(res) / float(np.median(res)),
            Mratio_med=float(np.median(rat)), Mratio_min=min(rat), Mratio_max=max(rat),
            ell_range=[min(z["ell"] for z in rr), max(z["ell"] for z in rr)],
            out_of_band=sum(1 for z in rr if z["Mstable"] is None or not (0.05 <= z["Mstable"]/z["ell"] <= 0.60)),
            rows_rand=rr, rows_div=rd,
        )
        o = out[str(Y)]
        print("Y=%d  P(x0|Y)=%.2e (%d divisors in block)  div mindev=%s" % (
            Y, o["p_div"], o["n_div_in_block"], ["%.3f" % v for v in o["div_mindev"]]))
        print("   random x0: median M=%.0f max=%d  tail factor %.1f  M/ell med %.3f [%.3f,%.3f]  unresolved %d/%d" % (
            o["M_med"], o["M_max"], o["tail_factor"], o["Mratio_med"], o["Mratio_min"], o["Mratio_max"], unres, n))
    json.dump(out, open("piece.json", "w"), indent=1)
