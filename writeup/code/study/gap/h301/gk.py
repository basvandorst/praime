"""Does the band's beta-density keep Gauss-Kuzmin / Levy / Galambos? Section 346.

The derivation of median V ~ C (ln n)^2 assumes the partial quotients of
beta = Y/x^2, x drawn from the band, behave like those of a Gauss-measure real.
The band's density is (1/2) beta^{-3/2} on [1/4,1), not the Gauss measure, so this
is an assumption and it is tested here, in exact integer arithmetic.
"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from vlib import cf_partial_quotients, max_a_upto

SEED = 20261227301
Y = 10**13
X = math.isqrt(Y)
rng = np.random.default_rng(SEED)
xs = [int(v) for v in rng.integers(X + 1, 2 * X + 1, size=4000)]

# --- Gauss-Kuzmin tail on the band, pooling a_2.. (a_1 is pinned by beta in [1/4,1)) ---
pool, a1 = [], []
for x in xs:
    a, q = cf_partial_quotients(Y, x, 10**9)
    if a:
        a1.append(a[0])
        pool.extend(a[1:14])
pool = np.array(pool)
print("a_1 on the band takes values %s  (beta in [1/4,1) pins it: no heavy tail in a_1)"
      % sorted(set(a1)))
print("\nGauss-Kuzmin tail P(a >= M), pooled a_2..a_14 over 4000 band beta (%d values):" % pool.size)
print("    M     empirical    log2(1+1/M)    ratio")
rows = []
for M in (1, 2, 3, 5, 10, 20, 50, 100, 1000):
    emp = float((pool >= M).mean())
    th = math.log2(1 + 1.0 / M)
    rows.append({"M": M, "emp": emp, "theory": th, "ratio": emp / th})
    print("  %5d   %.5f      %.5f       %.3f" % (M, emp, th, emp / th))

# --- Levy: ln q_k / k -> pi^2/(12 ln 2) = 1.18657 ---
lev = []
for x in xs[:1500]:
    a, q = cf_partial_quotients(Y, x, 10**12)
    if len(q) > 8:
        lev.append(math.log(q[8]) / 8)
print("\nLevy constant ln(q_8)/8 : mean %.5f  median %.5f   (pi^2/(12 ln2) = %.5f)"
      % (np.mean(lev), np.median(lev), math.pi**2 / (12 * math.log(2))))

# --- Galambos: median of max_{i<=k} a_i should be ~ k/(ln2)^2 = 2.081 k ---
print("\nGalambos: median of max a_i against 2.081 k")
gal = []
for n in (10, 10**2, 10**3, 10**4, 10**5, 10**6):
    ma = np.array([max_a_upto(Y, x, n)[0] for x in xs[:2000]], dtype=float)
    kk = np.array([max_a_upto(Y, x, n)[1] for x in xs[:2000]], dtype=float) - 1.0
    med, k = float(np.median(ma)), float(kk.mean())
    gal.append({"n": n, "median_max_a": med, "k": k, "pred": 2.081 * k, "ratio": med / (2.081 * k)})
    print("    n=%-9d median max a = %5.1f   k = %5.2f   2.081k = %5.2f   ratio %.3f"
          % (n, med, k, 2.081 * k, med / (2.081 * k)))

json.dump({"a1_values": sorted(set(a1)), "gk": rows,
           "levy_mean": float(np.mean(lev)), "levy_median": float(np.median(lev)),
           "galambos": gal}, open("gk.json", "w"), indent=1)
