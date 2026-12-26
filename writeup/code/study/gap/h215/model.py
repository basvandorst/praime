#!/usr/bin/env python3
"""h215: is the passage mass explained by the arithmetic progression of step j/k alone?
Model 1 (no drift): t_x = t_start + (x - x_start) j/k.   Model 2 (m=1 harmonic): (1/pi)|D_1|.
Usage: model.py Y X n seed out.json"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

Yc, X, n, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
Ys = rng.integers(Yc, Yc + max(1000, int(1e-3 * Yc)), size=n)
Bt, Bm, Bh, Kk, Jj, Ll, Dr = [], [], [], [], [], [], []
for Y in Ys:
    Y = int(Y)
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * g ** (-1 / 6)
    kn, xn, psin, tn = k[nar], xs[nar], psi[nar], t[nar]
    if kn.size == 0:
        continue
    rn = Y % x2[nar]
    jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    newrun = np.ones(xn.size, dtype=bool); newrun[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) |
                                                         (jn[1:] != jn[:-1]) | (np.diff(xn) != 1))
    start = np.flatnonzero(newrun)
    lens = np.diff(np.append(start, xn.size))
    idx = np.repeat(start, lens)                      # index of each column's passage start
    off = (xn - xn[idx]).astype(np.float64)
    jk = (jn[idx] / kn[idx]).astype(np.float64)
    tm = tn[idx] + off * jk                           # no-drift model argument
    psim = (tm - np.floor(tm)) - 0.5
    B = np.add.reduceat(psin, start)
    Bmod = np.add.reduceat(psim, start)
    # m = 1 harmonic of the no-drift model: |D_1| / pi with D_1 the Dirichlet kernel
    kth, jth, lth = kn[start].astype(np.float64), jn[start].astype(np.float64), lens.astype(np.float64)
    num = np.abs(np.sin(np.pi * jth * lth / kth)); den = np.abs(np.sin(np.pi * jth / kth))
    Bharm = np.where(den > 1e-12, num / np.maximum(den, 1e-12) / np.pi, lth / np.pi)
    # drift size over the passage, in cycles: how far beta' moves from n + j/k
    bp = (Y % x2[nar]) / x2[nar].astype(np.float64)
    eps = bp - (nn + jn / kn)
    drift = np.abs(np.add.reduceat(np.zeros_like(eps), start) + (xn * eps)[np.append(start[1:], xn.size) - 1]
                   - (xn * eps)[start])
    Bt.append(np.abs(B)); Bm.append(np.abs(Bmod)); Bh.append(Bharm)
    Kk.append(kn[start]); Jj.append(jn[start]); Ll.append(lens); Dr.append(drift)
Bt, Bm, Bh = np.concatenate(Bt), np.concatenate(Bm), np.concatenate(Bh)
Kk, Jj, Ll, Dr = np.concatenate(Kk), np.concatenate(Jj), np.concatenate(Ll), np.concatenate(Dr)
jmin = np.minimum(Jj % Kk, (-Jj) % Kk).astype(np.float64)
res = dict(Y=Yc, X=X, npass=int(Bt.size),
           mean_absB=round(float(Bt.mean()), 4), mean_model=round(float(Bm.mean()), 4),
           mean_harm=round(float(Bh.mean()), 4),
           ratio_model=round(float(Bm.mean() / Bt.mean()), 4),
           ratio_harm=round(float(Bh.mean() / Bt.mean()), 4),
           corr_model=round(float(np.corrcoef(Bt, Bm)[0, 1]), 4),
           corr_harm=round(float(np.corrcoef(Bt, Bh)[0, 1]), 4),
           median_drift_cycles=round(float(np.median(Dr)), 4),
           mean_drift_cycles=round(float(Dr.mean()), 4),
           frac_jmin1=round(float((jmin == 1).mean()), 4),
           mean_k=round(float(Kk.mean()), 3))
# by jmin: truth vs the two models
o = {}
for lo, hi in [(1, 2), (2, 3), (3, 4), (4, 6), (6, 10), (10, 1e9)]:
    m = (jmin >= lo) & (jmin < hi)
    if m.sum() > 50:
        o[f"{lo}-{hi}"] = [round(float(Bt[m].mean()), 4), round(float(Bm[m].mean()), 4),
                           round(float(Bh[m].mean()), 4), int(m.sum())]
res['truth_model_harm_by_jmin'] = o
o = {}
for lo, hi in [(3, 5), (5, 7), (7, 10), (10, 14), (14, 20), (20, 1e9)]:
    m = (Kk >= lo) & (Kk < hi)
    if m.sum() > 50:
        o[f"{lo}-{hi}"] = [round(float(Bt[m].mean()), 4), round(float(Bm[m].mean()), 4),
                           round(float(Bh[m].mean()), 4), int(m.sum()),
                           round(float(jmin[m].mean()), 2)]
res['truth_model_harm_by_k'] = o
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
