"""h222 Q1-Q4: the mechanism of the sawtooth truncation error for quadratic floor sums.

err(M,N) = (M-truncated series) - F, measured exactly (F by integer arithmetic, series in float64
with exact fractional parts (a t^2 mod q)/q).  Fits |err| ~ c N^p M^-s, and M_min ~ N^(p/s).
"""
import json
import sys

import numpy as np
from sympy import nextprime


def series_errors(a, q, N, Ms, M_max):
    t = np.arange(N, dtype=np.int64)
    r_obj = (a * (t.astype(object) ** 2)) % q
    r = np.array([int(v) for v in r_obj], dtype=np.int64)
    n_int = int(np.sum(r == 0))
    F = int(sum((a * int(tt) ** 2) // q for tt in t))
    T2 = int(N * (N - 1) * (2 * N - 1) // 6)
    main = (a * T2) / q - N / 2 + n_int / 2.0
    x = r.astype(np.float64) / q

    c = np.empty(M_max + 1, dtype=np.float64)
    c[0] = 0.0
    two_pi_x = 2.0 * np.pi * x
    for m in range(1, M_max + 1):
        c[m] = np.sin(m * two_pi_x).sum() / (np.pi * m)
    est = main + np.cumsum(c)
    err = est - F
    ok = np.abs(err) < 0.5
    m_min = None
    for M in range(1, M_max + 1):
        if ok[M:].all():
            m_min = M
            break
    # nearest-integer statistics at M_min
    near = None
    max_term = None
    if m_min:
        frac = np.minimum(x, 1.0 - x)
        frac[r == 0] = 0.0
        near = int(np.sum((frac > 0) & (frac < 1.0 / m_min)))
        nz = frac[frac > 0]
        max_term = float(1.0 / (np.pi * m_min * nz.min())) if nz.size else None
    return {"N": N, "a": a, "F": F, "M_min": m_min, "n_int": n_int,
            "near_at_Mmin": near, "max_term_at_Mmin": max_term,
            "errs": {str(M): float(err[M]) for M in Ms if M <= M_max}}


def main():
    q = int(nextprime(10 ** 9))
    rng = np.random.default_rng(26122026)
    alphas = [int(rng.integers(10 ** 8, 10 ** 9)) for _ in range(4)]
    rows = []
    for N in (200, 400, 800, 1600, 3200, 6400):
        Ms = [max(1, N // 8), max(1, N // 4), max(1, N // 2), N, 2 * N]
        for a in alphas:
            rows.append(series_errors(a, q, N, Ms, 4 * N))
            rr = rows[-1]
            print(N, a, "M_min", rr["M_min"], "ratio",
                  None if not rr["M_min"] else round(rr["M_min"] / N, 3),
                  "near", rr["near_at_Mmin"],
                  "err@N", round(rr["errs"].get(str(N), float("nan")), 4))

    # Q1 fit: log|err| = log c + p log N - s log M  (pooled, only |err| in a sane range)
    A, Y = [], []
    for r in rows:
        for Ms_, e in r["errs"].items():
            M = int(Ms_)
            if 1e-6 < abs(e) < 50:
                A.append([1.0, np.log(r["N"]), -np.log(M)])
                Y.append(np.log(abs(e)))
    A = np.array(A)
    Y = np.array(Y)
    coef, res, rank, sv = np.linalg.lstsq(A, Y, rcond=None)
    pred = A @ coef
    r2 = 1 - np.sum((Y - pred) ** 2) / np.sum((Y - Y.mean()) ** 2)
    # bootstrap error bars
    boots = []
    rs = np.random.default_rng(7)
    for _ in range(300):
        idx = rs.integers(0, len(Y), len(Y))
        cb, *_ = np.linalg.lstsq(A[idx], Y[idx], rcond=None)
        boots.append(cb)
    boots = np.array(boots)
    p_hat, s_hat = float(coef[1]), float(coef[2])
    p_se, s_se = float(boots[:, 1].std()), float(boots[:, 2].std())

    # Q2: exponent of M_min in N, pooled
    xs = [(np.log(r["N"]), np.log(r["M_min"])) for r in rows if r["M_min"]]
    slope = None
    slope_se = None
    if len(xs) >= 4:
        X = np.array([u for u, _ in xs])
        YY = np.array([v for _, v in xs])
        slope = float(np.polyfit(X, YY, 1)[0])
        bs = []
        for _ in range(300):
            idx = rs.integers(0, len(X), len(X))
            bs.append(np.polyfit(X[idx], YY[idx], 1)[0])
        slope_se = float(np.std(bs))

    out = {"q": q, "alphas": alphas, "rows": rows,
           "fit": {"p": round(p_hat, 4), "p_se": round(p_se, 4),
                   "s": round(s_hat, 4), "s_se": round(s_se, 4),
                   "logc": round(float(coef[0]), 4), "R2": round(float(r2), 4),
                   "n_points": len(Y), "p_over_s": round(p_hat / s_hat, 4)},
           "M_min_exponent": None if slope is None else round(slope, 4),
           "M_min_exponent_se": None if slope_se is None else round(slope_se, 4),
           "near_median": float(np.median([r["near_at_Mmin"] for r in rows if r["near_at_Mmin"] is not None])),
           }
    print(json.dumps({k: out[k] for k in ("fit", "M_min_exponent", "M_min_exponent_se", "near_median")}, indent=1))
    with open("harm2.json", "w") as f:
        json.dump(out, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
