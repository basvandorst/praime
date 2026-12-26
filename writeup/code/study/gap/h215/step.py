#!/usr/bin/env python3
"""h215: the passage is an AP of step ||beta'|| with a quadratic perturbation gamma h^2.
Checks (i) alpha_x = {Y/x - n x} exactly, (ii) |B| ~ C min(ell, 1/(2||beta'||)),
(iii) the distribution of ||beta'|| over passages, (iv) the resulting 1 + ln(ell) law.
Usage: step.py Y X n seed out.json"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

Yc, X, n, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
Ys = rng.integers(Yc, Yc + max(1000, int(1e-3 * Yc)), size=n)
Bt, TH, LL, GG, KK, JJ, idmax = [], [], [], [], [], [], 0.0
for Y in Ys:
    Y = int(Y)
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * g ** (-1 / 6)
    kn, xn, psin = k[nar], xs[nar], psi[nar]
    if kn.size == 0:
        continue
    rn = Y % x2[nar]
    bp = rn / x2[nar].astype(np.float64)                       # beta'
    jn = np.rint(kn * bp).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    # (i) identity alpha = {Y/x - n x} with n = floor(Y/x^2)
    nfl = (Y // (x2[nar]))
    idt = np.abs(((Y % xn) / xn.astype(np.float64)) - (((Y % xn) / xn.astype(np.float64) - nfl * xn) % 1.0))
    idmax = max(idmax, float(np.max(np.minimum(idt, 1 - idt))))
    newrun = np.ones(xn.size, dtype=bool); newrun[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) |
                                                         (jn[1:] != jn[:-1]) | (np.diff(xn) != 1))
    start = np.flatnonzero(newrun)
    B = np.add.reduceat(psin, start)
    lens = np.diff(np.append(start, xn.size)).astype(np.float64)
    bps = bp[start]
    th = np.minimum(bps % 1.0, 1.0 - (bps % 1.0))               # ||beta'||
    Bt.append(np.abs(B)); TH.append(th); LL.append(lens); GG.append(g[nar][start])
    KK.append(kn[start]); JJ.append(jn[start])
Bt, TH, LL, GG = np.concatenate(Bt), np.concatenate(TH), np.concatenate(LL), np.concatenate(GG)
KK, JJ = np.concatenate(KK), np.concatenate(JJ)
M = np.minimum(LL, 1.0 / (2.0 * np.maximum(TH, 1e-15)))
res = dict(Y=Yc, X=X, npass=int(Bt.size), identity_max_err=idmax,
           mean_absB=round(float(Bt.mean()), 4), mean_M=round(float(M.mean()), 4),
           C_absB_over_M=round(float((Bt / M).mean()), 4),
           ratio_means=round(float(Bt.mean() / M.mean()), 4),
           corr_absB_M=round(float(np.corrcoef(Bt, M)[0, 1]), 4),
           mean_len=round(float(LL.mean()), 3), mean_theta=round(float(TH.mean()), 5),
           median_theta=round(float(np.median(TH)), 5),
           mean_gamma_l2=round(float((GG * LL ** 2).mean()), 4),
           pred_1_plus_ln_l=round(1 + math.log(float(LL.mean())), 4),
           implied_const=round(float(Bt.mean()) / (1 + math.log(float(LL.mean()))), 5))
o = {}
for lo, hi in [(0, 0.01), (0.01, 0.02), (0.02, 0.04), (0.04, 0.08), (0.08, 0.15), (0.15, 0.25), (0.25, 0.5)]:
    m = (TH >= lo) & (TH < hi)
    if m.sum() > 50:
        o[f"{lo}-{hi}"] = [round(float(Bt[m].mean()), 4), round(float(M[m].mean()), 3),
                           round(float((Bt[m] / M[m]).mean()), 4), int(m.sum())]
res['absB_M_ratio_by_theta'] = o
# distribution of ||beta'||: uniform on (0, 1/2)?
hist, edges = np.histogram(TH, bins=10, range=(0, 0.5))
res['theta_hist_10bins'] = [round(float(h / hist.sum()), 4) for h in hist]
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
