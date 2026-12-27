"""P1, P5 and the first piece: which beta-population carries the growth. Section 346.

P1: Spearman rho between V and max_{i<=k} a_i^2 at n = 10^4, >= 400 beta.
P5: split at the median of max a_i; upper/lower median V ratio and their growth.
Also: the first piece x = X, reported separately and never pooled.
"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from vlib import V_float, max_a_upto, cf_partial_quotients

SEED = 20261227301
Y = 10**13
X = math.isqrt(Y)
NS = [10, 10**2, 10**3, 10**4, 10**5, 10**6]

rng = np.random.default_rng(SEED)
xs = [int(v) for v in rng.integers(X + 1, 2 * X + 1, size=2000)]

out = {}

# --- the structural quantity max a_i over q_i <= n, and V, at every n ---
V = {n: np.array([V_float(Y, x, n) for x in xs]) for n in NS}
MA = {n: np.array([max_a_upto(Y, x, n)[0] for x in xs], dtype=np.float64) for n in NS}
KK = {n: np.array([max_a_upto(Y, x, n)[1] for x in xs], dtype=np.float64) for n in NS}


def spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(np.float64)
    rb = np.argsort(np.argsort(b)).astype(np.float64)
    ra -= ra.mean(); rb -= rb.mean()
    return float((ra * rb).sum() / math.sqrt((ra * ra).sum() * (rb * rb).sum()))


print("P1  Spearman rho( V , max a_i^2 )   [registered >= 0.60 at n = 1e4]")
p1 = {}
for n in NS:
    r = spearman(V[n], MA[n] ** 2)
    p1[n] = r
    print("    n=%-9d rho = %.4f     median max a_i = %5.1f    mean k = %.2f  (Levy 0.843 ln n = %.2f)"
          % (n, r, np.median(MA[n]), KK[n].mean(), 0.843 * math.log(n)))
out["P1"] = {str(k): v for k, v in p1.items()}

# --- P5: split at the median of max a_i ---
print("\nP5  split at median of max a_i   [registered upper/lower median V >= 3 at n = 1e4]")
p5 = {}
for n in NS:
    thr = np.median(MA[n])
    lo = V[n][MA[n] <= thr]
    hi = V[n][MA[n] > thr]
    p5[n] = {"thr": float(thr), "med_lo": float(np.median(lo)), "med_hi": float(np.median(hi)),
             "ratio": float(np.median(hi) / np.median(lo)), "n_lo": int(lo.size), "n_hi": int(hi.size)}
    print("    n=%-9d median V  low=%8.3f  high=%9.3f   ratio=%6.2f   (%d/%d)"
          % (n, p5[n]["med_lo"], p5[n]["med_hi"], p5[n]["ratio"], lo.size, hi.size))
out["P5"] = {str(k): v for k, v in p5.items()}

print("\n    growth of each half across decades (slope of median V):")
for key in ("med_lo", "med_hi"):
    row = []
    for i in range(len(NS) - 1):
        s = math.log(p5[NS[i + 1]][key] / p5[NS[i]][key]) / math.log(10)
        row.append("%.3f" % s)
    print("      %-7s %s" % (key, "  ".join(row)))

# --- the first piece, separately ---
print("\nFirst piece x = X = %d   (beta = Y/X^2, Y = 10^13 not a square)" % X)
a_list, q_list = cf_partial_quotients(Y, X, 10**6)
fp = {}
for n in NS:
    v = V_float(Y, X, n)
    fp[n] = {"V": v, "V_over_n": v / n, "ratio_to_band_median": v / float(np.median(V[n]))}
    print("    n=%-9d V=%14.2f   V/n=%10.4f   V/median(band)=%12.1f"
          % (n, v, v / n, fp[n]["ratio_to_band_median"]))
print("    beta_first = %d/%d = %.12f ;  first partial quotients %s"
      % (Y % (X * X), X * X, (Y % (X * X)) / (X * X), a_list[:8]))
out["first_piece"] = {"X": X, "a_list": a_list[:12], "per_n": {str(k): v for k, v in fp.items()}}

json.dump(out, open("popn.json", "w"), indent=1)
