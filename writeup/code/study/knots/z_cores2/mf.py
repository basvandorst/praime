# Sieve-level test: A_z(k) = (P/M_z) sum_{j in cell, j = 1 mod 4, spf(j) > z} chi_k(j); V_z = (E_k[A_z^2] - P^2/M_z)/P.
# Does V_z approach the prime value V as z grows, and how fast? argv: tag nsub
import numpy as np, math, sys, json
from sympy import primerange, factorint
tag = sys.argv[1]; nsub = int(sys.argv[2])
d = np.load(f"sums_{tag}.npz"); ks = d["ks"]; x1, x2 = int(d["x1"]), int(d["x2"]); primes = d["primes"]
Bg = d["Bg"]; S_all = Bg.sum(axis=(0, 1), dtype=np.int64).astype(float); del Bg
P = len(primes)
js = np.arange(x1, x2, dtype=np.int64); W = len(js)
spf = np.zeros(W, dtype=np.int64)
for q in primerange(2, int(x2 ** 0.5) + 1):
    start = (-x1) % q; sel = np.arange(start, W, q); z0 = spf[sel] == 0; spf[sel[z0]] = q
spf[spf == 0] = 10 ** 9      # primes
m1 = js % 4 == 1
zs = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 41, 53, 71, 101, 149, 199, 293, 401, 499, 631]
# bin index of spf among thresholds: bin b = number of thresholds < spf  -> sum over bins > b(z)
thr = np.array(zs); bidx = np.searchsorted(thr, spf, side="left")      # spf > thr[b-1] ... count of thresholds < spf
Mz = [int(((spf > z) & m1).sum()) for z in zs]
tabs = {}
def chi_col(k):
    f = list(factorint(int(k)).keys()); v = np.ones(W, dtype=np.int8)
    for q in f:
        if q not in tabs:
            t = np.full(q, -1, dtype=np.int8); t[(np.arange(1, q, dtype=np.int64) ** 2) % q] = 1; t[0] = 0; tabs[q] = t
        v = v * tabs[q][js % q]
    return v
res = {}
rng = np.random.default_rng(3)
for cls in (1, 3):
    idx = np.nonzero(ks % 4 == cls)[0]; sub = np.sort(rng.choice(idx, size=min(nsub, len(idx)), replace=False))
    A = np.zeros((len(sub), len(zs))); S = S_all[sub]
    for t, i in enumerate(sub):
        v = chi_col(ks[i]).astype(np.int64) * m1
        bc = np.bincount(bidx, weights=v, minlength=len(zs) + 1)       # per spf-bin signed sums
        tail = np.cumsum(bc[::-1])[::-1]                                # tail[b] = sum over bins >= b
        for a, z in enumerate(zs): A[t, a] = tail[a + 1] if a + 1 < len(tail) else 0.0   # spf > z  <=> bin index >= a+1
    out = {}
    for a, z in enumerate(zs):
        Az = A[:, a] * (P / Mz[a]); v = (Az ** 2 - P ** 2 / Mz[a]) / P
        out[z] = (float(v.mean()), float(v.std() / math.sqrt(len(sub))), float(np.corrcoef(Az, S)[0, 1]), Mz[a], float(np.polyfit(Az, S, 1)[0]))
    VS = ((S ** 2 - P) / P)
    out["prime"] = (float(VS.mean()), float(VS.std() / math.sqrt(len(sub))), 1.0, P, 1.0)
    res[cls] = out
    print(f"=== class {cls}: {len(sub)} k's; prime V on this subsample {VS.mean():+.4f} ± {VS.std()/math.sqrt(len(sub)):.4f} (k-s.e.) ===")
    print("  z     M_z    V_z (k-s.e.)      corr(A_z,S)  slope S~A_z")
    for z in zs: print("  %4d %6d  %+.4f ± %.4f   %+.3f   %+.3f" % (z, out[z][3], out[z][0], out[z][1], out[z][2], out[z][4]))
json.dump({str(c): {str(a): b for a, b in o.items()} for c, o in res.items()}, open(f"mf_{tag}.json", "w"), indent=1)
