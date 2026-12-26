#!/usr/bin/env python3
"""h207: E_3(eps) at the window resolution eps = 1/|W| for the realised Theorem N frequencies,
and the focusing-gap identity ratio_6 = 9 * excess (random model). Energy routine from h205/freqs.py."""
import sys, json, math
import numpy as np
Y = int(float(sys.argv[1])); X = int(sys.argv[2])
W = int(1.145 * (Y / (X + 1) ** 3) ** (-1 / 3)) + 3
ks = np.arange(1, W + 1, dtype=np.float64)
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); x2 = xs * xs; xf = xs.astype(np.float64)
beta = (Y % x2) / x2.astype(np.float64); gamma = Y / xf ** 3
kb = np.outer(beta, ks); val = np.outer(gamma, ks * ks) + np.abs(kb - np.rint(kb))
kmin = np.argmin(val, axis=1); k = kmin + 1
nar = k > 0.44 * gamma ** (-1 / 6)
kn = k[nar].astype(np.int64); jn = np.rint(kn * beta[nar]).astype(np.int64) % kn
nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
nu = np.unique(np.round(2.0 * np.sqrt(nn + jn / kn), 12))
N = len(nu); Lam = float(nu.max() - nu.min())
Wlen = math.sqrt(2 * Y) - math.sqrt(Y); eps = 1.0 / Wlen
s3 = (nu[:, None, None] + nu[None, :, None] + nu[None, None, :]).ravel(); s3.sort()
def E(e):
    lo = np.searchsorted(s3, s3 - e, 'left'); hi = np.searchsorted(s3, s3 + e, 'right')
    return int((hi - lo).sum())
e0, ee = E(1e-12), E(eps)
d = dict(Y=Y, X=X, N=N, Lambda=round(Lam, 4), Wlen=round(Wlen, 2), eps=float(f"{eps:.4e}"),
         E3_0_over_diag=round(e0 / (6 * N ** 3), 4), E3_eps_over_diag=round(ee / (6 * N ** 3), 3),
         excess=round(ee / (6 * N ** 3) - e0 / (6 * N ** 3), 3),
         excess_random_pred=round(eps * N ** 3 / (9 * Lam), 3),
         focus_floor_p6=round(N ** 3 / (Lam * Wlen), 2))
d["nine_times_excess"] = round(9 * d["excess"], 2)
print(json.dumps(d))
json.dump(d, open(f"e{X}.json", "w"), indent=1)
