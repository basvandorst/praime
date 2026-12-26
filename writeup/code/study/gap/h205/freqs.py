#!/usr/bin/env python3
"""h205: the Theorem N frequency system of one block, its spacing, and the near-additive-energy
E_s(eps) = #{ordered 2s-tuples with |sum of s minus sum of s| <= eps}, for s = 2, 3, against the
diagonal and against a random control with the same count and spread.
Usage: freqs.py Y X out.json"""
import sys, json, math
import numpy as np

Y = int(float(sys.argv[1])); X = int(sys.argv[2]); out = sys.argv[3]
rng = np.random.default_rng(20261226)

# --- the realised narrow labels at this Y on the block x in (X, 2X], exactly as in h204/window.py
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
x2 = xs * xs
xf = xs.astype(np.float64)
W = int(1.145 * (Y / (X + 1) ** 3) ** (-1 / 3)) + 3
ks = np.arange(1, W + 1, dtype=np.float64)
beta = (Y % x2) / x2.astype(np.float64)
gamma = Y / xf ** 3
kb = np.outer(beta, ks)
val = np.outer(gamma, ks * ks) + np.abs(kb - np.rint(kb))
kmin = np.argmin(val, axis=1)
k = (kmin + 1).astype(np.int64)
k1 = 0.44 * gamma ** (-1 / 6)
K0 = 1.145 * gamma ** (-1 / 3)
nar = k > k1
kn = k[nar]
kbn = kn * beta[nar]
jn = np.rint(kbn).astype(np.int64) % kn
nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
L = nn + jn / kn
nu = 2.0 * np.sqrt(L)
nu_u = np.unique(np.round(nu, 12))

res = dict(Y=Y, X=X, eta=round(math.log(X) / math.log(Y) - 1 / 3, 4),
           K0_lo=round(float(K0.min()), 2), K0_hi=round(float(K0.max()), 2),
           k1_lo=round(float(k1.min()), 2), k1_hi=round(float(k1.max()), 2),
           n_passages_raw=int(nar.sum()), N=int(len(nu_u)),
           n_range=[int(nn.min()), int(nn.max())], k_range=[int(kn.min()), int(kn.max())],
           Lambda=round(float(nu_u.max() - nu_u.min()), 4),
           L_max=round(float(L.max()), 4))
g = np.diff(np.sort(nu_u))
res["gap_min"] = float(f"{g.min():.3e}")
res["gap_mean"] = float(f"{g.mean():.3e}")
res["gap_pred_min"] = float(f"{1/(2*float(K0.max())**2*math.sqrt(float(L.max()))):.3e}")
res["gap_pred_mean"] = float(f"{res['Lambda']/len(nu_u):.3e}")

EPS = [1e-12, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]

def energy(v, s, eps_list):
    """#{ordered 2s-tuples: |sum_s - sum_s| <= eps}, by sorting the s-fold sums."""
    n = len(v)
    if s == 2:
        sums = (v[:, None] + v[None, :]).ravel()
    else:
        sums = (v[:, None, None] + v[None, :, None] + v[None, None, :]).ravel()
    sums.sort()
    o = {}
    for eps in eps_list:
        lo = np.searchsorted(sums, sums - eps, side='left')
        hi = np.searchsorted(sums, sums + eps, side='right')
        o[eps] = int((hi - lo).sum())
    return o, len(sums)

for s, dia in ((2, 2), (3, 6)):
    e, nsum = energy(nu_u, s, EPS)
    N = len(nu_u)
    # random control: same count, same spread, uniform
    vr = np.sort(rng.random(N) * res["Lambda"] + nu_u.min())
    er, _ = energy(vr, s, EPS)
    # random prediction for the excess: 2 eps * (nsum)^2 / (s * Lambda)
    res[f"E{s}"] = {f"{eps:g}": e[eps] for eps in EPS}
    res[f"E{s}_rand"] = {f"{eps:g}": er[eps] for eps in EPS}
    res[f"E{s}_diag_pred"] = dia * N ** s
    res[f"E{s}_ratio_to_diag"] = {f"{eps:g}": round(e[eps] / (dia * N ** s), 3) for eps in EPS}
    res[f"E{s}_excess_pred"] = {f"{eps:g}": round(2 * eps * nsum ** 2 / (s * res["Lambda"])) for eps in EPS}
    # slope of excess against eps
    xs_ = np.array([1e-7, 1e-6, 1e-5, 1e-4, 1e-3])
    ys_ = np.array([max(e[eps] - e[1e-12], 1) for eps in xs_], float)
    res[f"E{s}_slope"] = round(float(np.polyfit(np.log(xs_), np.log(ys_), 1)[0]), 3)
    ysr = np.array([max(er[eps] - er[1e-12], 1) for eps in xs_], float)
    res[f"E{s}_slope_rand"] = round(float(np.polyfit(np.log(xs_), np.log(ysr), 1)[0]), 3)

json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
