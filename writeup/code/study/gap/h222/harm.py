"""h222 P5: how many harmonics the sawtooth route needs for an EXACT quadratic floor sum.

floor(x) = x - 1/2 + s(x),  s(x) = sum_{m>=1} sin(2 pi m x)/(pi m)   (x not an integer),
so   F = alpha*T2 - N/2 + sum_t s(alpha t^2) + (1/2)#{t: alpha t^2 in Z}.

M_min(alpha,N) = least M such that the M-truncated series rounds to F and stays correct for
every M' in [M, M_max].  alpha = a/q with q a large prime, so frac(alpha t^2) = (a t^2 mod q)/q
is exact in floating point.  Cost of the scan is O(M_max * N) once (cumulative sum over m).
"""
import json
import sys

import numpy as np
from sympy import nextprime


def m_min(a, q, N, M_max):
    t = np.arange(N, dtype=np.int64)
    r = (a * (t.astype(object) ** 2)) % q           # exact python ints
    r = np.array([int(v) for v in r], dtype=np.float64)
    r_int = np.array([int(v) for v in ((a * (t.astype(object) ** 2)) % q)], dtype=np.int64)
    n_int_pts = int(np.sum(r_int == 0))

    F = int(sum((a * int(tt) ** 2) // q for tt in t))
    T2 = int(N * (N - 1) * (2 * N - 1) // 6)
    main = (a * T2) / q - N / 2 + n_int_pts / 2.0

    x = r / q                                        # frac(alpha t^2), exact
    c = np.empty(M_max + 1, dtype=np.float64)
    c[0] = 0.0
    for m in range(1, M_max + 1):
        c[m] = np.sum(np.sin(2.0 * np.pi * m * x)) / (np.pi * m)
    est = main + np.cumsum(c)
    ok = np.abs(est - F) < 0.5
    # least M after which it is correct for every larger M in range
    good_from = None
    for M in range(1, M_max + 1):
        if ok[M:].all():
            good_from = M
            break
    return {"N": N, "F": F, "M_min": good_from, "M_max": M_max,
            "err_at_Mmax": float(est[M_max] - F), "n_int_pts": n_int_pts,
            "min_frac": float(np.min(x[x > 0])) if np.any(x > 0) else None}


def main():
    rows = []
    q = int(nextprime(10 ** 7))
    for N in (100, 200, 400, 800, 1600):
        for a in (3, 1234567, 7654321):
            M_max = max(400, 14 * N)
            r = m_min(a, q, N, M_max)
            r["a"] = a
            r["q"] = q
            r["ratio"] = None if r["M_min"] is None else round(r["M_min"] / N, 3)
            rows.append(r)
            print(N, a, "M_min", r["M_min"], "ratio", r["ratio"], "err", round(r["err_at_Mmax"], 4))
    # fit exponent of M_min in N, per a
    fits = {}
    for a in (3, 1234567, 7654321):
        xs = [(np.log(r["N"]), np.log(r["M_min"])) for r in rows if r["a"] == a and r["M_min"]]
        if len(xs) >= 3:
            X = np.array([p[0] for p in xs])
            Y = np.array([p[1] for p in xs])
            slope = float(np.polyfit(X, Y, 1)[0])
            fits[str(a)] = round(slope, 4)
    out = {"rows": rows, "fitted_exponents": fits,
           "ratios": [r["ratio"] for r in rows]}
    print(json.dumps({"fitted_exponents": fits}, indent=1))
    with open("harm.json", "w") as f:
        json.dump(out, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
