"""h210: variance decomposition of V' = sum_x ind_x into diagonal and covariance profile in d = x'-x.
Also checks the identity alpha_x = {x beta'_x}. Random Y, exact minimiser.
Usage: cov.py Y0 X npts seed out.json"""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206"); sys.path.insert(0, ".")
from real_window import CP, K0C
from safe import best_exact

Y0, X, npts, seed = (int(sys.argv[i]) for i in range(1, 5)); out = sys.argv[5]
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); xf = xs.astype(np.float64)
rng = np.random.default_rng(seed)
Ys = Y0 + rng.integers(0, int(0.1 * Y0), size=npts)
M = np.empty((npts, len(xs)), dtype=np.int8)
alpha_err = 0.0
for i, Y in enumerate(Ys.tolist()):
    ind, a, g, al, nr, w = best_exact(float(Y), xf)
    M[i] = ind
    if i < 5:   # identity alpha_x = {x beta'_x}
        bp = np.mod(Y / xf**2.0, 1.0)
        pred = np.mod(xf * bp, 1.0)
        alpha_err = max(alpha_err, float(np.abs(((pred - al + 0.5) % 1.0) - 0.5).max()))
Mf = M.astype(np.float64)
V = Mf.sum(axis=1)
p = Mf.mean(axis=0)                       # per-column on-probability
diag = float((p * (1 - p)).sum())
varV = float(V.var(ddof=1))
C = Mf - p                                 # centred
prof = []
for d in range(1, 301):
    c = float((C[:, :-d] * C[:, d:]).mean(axis=0).sum())   # sum over x of Cov(ind_x, ind_{x+d})
    prof.append(c)
prof = np.array(prof)
cum = 2 * np.cumsum(prof)
res = dict(Y0=Y0, X=X, npts=npts, seed=seed, alpha_identity_max_err=alpha_err,
           V_mean=float(V.mean()), var_V=varV, v=varV / float(V.mean()), diagonal=diag,
           v_diag=diag / float(V.mean()), offdiag_total=varV - diag,
           gamma_mid=float(Y0 / (1.5 * X) ** 3), two_gamma=2 * float(Y0 / (1.5 * X) ** 3),
           K0_bot=K0C * (Y0 / X ** 3) ** (-1 / 3.0), K0_top=K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0),
           prof_first20=[float(t) for t in prof[:20]],
           cum_at=[dict(d=d, cum=float(cum[d - 1]), implied_var=diag + float(cum[d - 1]))
                   for d in [1, 2, 5, 10, 20, 50, 100, 200, 300]])
json.dump(res, open(out, "w"), indent=1)
print("alpha identity max err %.2e   (alpha_x = {x beta'_x})" % alpha_err)
print("V mean %.2f  Var %.2f  v=%.4f | diagonal %.2f (v_diag %.4f)  off-diagonal %.2f" % (
    V.mean(), varV, varV / V.mean(), diag, diag / V.mean(), varV - diag))
print("Cov profile sum_x Cov(ind_x, ind_x+d), d=1..12:", np.round(prof[:12], 2))
for e in res["cum_at"]:
    print("  d<=%3d: 2*sum cov = %8.2f  -> implied var %8.2f (v=%.4f)" % (
        e["d"], e["cum"], e["implied_var"], e["implied_var"] / V.mean()))
