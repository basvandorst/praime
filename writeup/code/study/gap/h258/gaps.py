"""Idea 35 input: N*(Delta) = #{p in [X,2X] : gap(p) > c*Delta}. Exact integers."""
import json, sys
import numpy as np
from math import log

def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.flatnonzero(s)

def supply(X):
    p = primes_upto(2 * X + 1000)
    g = np.diff(p)
    lo = np.searchsorted(p, X); hi = np.searchsorted(p, 2 * X)
    g = g[lo:hi]; N = len(g)
    L = log(X)
    out = {"X": X, "N_primes": int(N), "log_X": round(L, 4), "mean_gap": round(float(g.mean()), 4)}
    for lab, thr in (("gap>logX", L), ("gap>2logX", 2 * L), ("gap>4logX", 4 * L),
                     ("gap>logX/4", L / 4)):
        out[lab] = round(float((g > thr).mean()), 5)
    return out

if __name__ == "__main__":
    res = [supply(int(float(a))) for a in sys.argv[1:]]
    for r in res:
        print("X=%.0e  N=%d  mean gap=%.3f (log X=%.3f)   frac gap>logX=%.4f  >2logX=%.4f  "
              ">4logX=%.4f  >logX/4=%.4f"
              % (r["X"], r["N_primes"], r["mean_gap"], r["log_X"], r["gap>logX"],
                 r["gap>2logX"], r["gap>4logX"], r["gap>logX/4"]))
    json.dump(res, open("gaps.json", "w"), indent=1)
