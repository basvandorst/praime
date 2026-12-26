#!/usr/bin/env python3
"""h205 analysis: (a) moments 2..8 of the narrow sum S over consecutive Y and its run structure;
(b) the candidate frequency set of a block (union over Y) and its spacing;
(c) the smallest NONZERO value of a 2s-fold signed sum of the realised frequencies, against 1/U."""
import json, math, sys
import numpy as np
from sympy import totient

out = {}

# --- (a) moments and runs of S
for X, f in ((5000, "w5000.npz"), (3600, "w3600.npz")):
    d = np.load(f)
    r = {}
    for name in ("S", "C"):
        a = np.asarray(d[name], float); c = a - a.mean(); v = c.var()
        r[name] = dict(mean=round(float(a.mean()), 3), sd=round(math.sqrt(v), 4),
                       m4=round(float((c**4).mean() / v**2), 3),
                       m6=round(float((c**6).mean() / v**3), 2),
                       m8=round(float((c**8).mean() / v**4), 1),
                       acf1=round(float(np.corrcoef(c[:-1], c[1:])[0, 1]), 4),
                       acf_N=round(float(np.corrcoef(c[:-174], c[174:])[0, 1]), 4),
                       acf_2N=round(float(np.corrcoef(c[:-348], c[348:])[0, 1]), 4))
        # run lengths of {|S - mean| > sd}
        hi = np.abs(c) > math.sqrt(v)
        runs = []; cur = 0
        for b in hi:
            if b: cur += 1
            elif cur: runs.append(cur); cur = 0
        if cur: runs.append(cur)
        r[name]["frac_above_sd"] = round(float(hi.mean()), 3)
        r[name]["runs_mean"] = round(float(np.mean(runs)), 1)
        r[name]["runs_max"] = int(max(runs))
        r[name]["n_runs"] = len(runs)
    r["N_narrow_mean"] = round(float(np.asarray(d["Nnar"], float).mean()), 1)
    r["var_over_N"] = round(float(np.asarray(d["S"], float).var() / np.asarray(d["Nnar"], float).mean()), 4)
    r["nY"] = int(len(d["S"]))
    out[f"block_{X}"] = r

# --- (b) candidate set over the block: all (n, j, k), k_1 < k <= K_0(2X), n in the realised range
Y = 10**8
for X in (5000, 3600):
    K0hi = 1.145 * (Y / (2 * X) ** 3) ** (-1 / 3)
    k1lo = 0.44 * (Y / (X + 1) ** 3) ** (-1 / 6)
    ns = range(int(Y // (2 * X) ** 2), int(Y // (X + 1) ** 2) + 1)
    nus = []
    for k in range(2, int(K0hi) + 1):
        if k <= k1lo: continue
        for j in range(k):
            if math.gcd(j, k) == 1 or (j == 0 and k == 1):
                for n in ns:
                    if n + j / k > 0: nus.append(2 * math.sqrt(n + j / k))
    v = np.unique(np.round(np.array(nus), 12)); g = np.diff(v)
    Lmax = (v.max() / 2) ** 2
    out[f"candidates_{X}"] = dict(K0hi=round(K0hi, 2), k1lo=round(k1lo, 2), n_lo=min(ns), n_hi=max(ns),
                                  N=len(v), Lambda=round(float(v.max() - v.min()), 4),
                                  gap_min=float(f"{g.min():.3e}"),
                                  gap_pred=float(f"{1/(2*K0hi**2*math.sqrt(Lmax)):.3e}"),
                                  gap_mean=float(f"{g.mean():.3e}"))

# --- (c) smallest nonzero signed sums of the realised set (s = 1, 2, 3)
f = json.load(open("f5000.json"))
# rebuild the realised set exactly as freqs.py did
X = 5000
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); x2 = xs * xs; xf = xs.astype(float)
W = int(1.145 * (Y / (X + 1) ** 3) ** (-1 / 3)) + 3
ks = np.arange(1, W + 1, dtype=float)
beta = (Y % x2) / x2.astype(float); gamma = Y / xf ** 3
kb = np.outer(beta, ks); val = np.outer(gamma, ks * ks) + np.abs(kb - np.rint(kb))
k = (np.argmin(val, axis=1) + 1).astype(np.int64)
nar = k > 0.44 * gamma ** (-1 / 6)
kn = k[nar]; jn = np.rint(kn * beta[nar]).astype(np.int64) % kn
nn = np.rint(Y / x2[nar].astype(float) - jn / kn).astype(np.int64)
nu = np.unique(np.round(2 * np.sqrt(nn + jn / kn), 12))
res_c = {}
for s in (1, 2, 3):
    if s == 1: sums = nu.copy()
    elif s == 2: sums = (nu[:, None] + nu[None, :]).ravel()
    else: sums = (nu[:, None, None] + nu[None, :, None] + nu[None, None, :]).ravel()
    u = np.unique(np.round(sums, 11))          # multiset-equal sums collapse
    d = np.diff(u)
    res_c[f"s{s}"] = dict(n_sums=int(len(sums)), n_distinct=int(len(u)),
                          min_nonzero=float(f"{d.min():.3e}"),
                          pct01=float(f"{np.percentile(d, 0.1):.3e}"))
res_c["one_over_U"] = 1e-4
out["min_nonzero"] = res_c
json.dump(out, open("ana.json", "w"), indent=1)
print(json.dumps(out, indent=1))
