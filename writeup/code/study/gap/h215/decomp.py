#!/usr/bin/env python3
"""h215: decompose sum|B| by the near-rationality class jmin = min(j, k-j).
Tests: is the bulk (jmin >= 4) scale-free?  does class j carry mass ~ A k/j?
does sum_j (share_j x mass_j) make a harmonic sum = ln k?
Usage: decomp.py Y X n seed out.json"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

Yc, X, n, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
Ys = rng.integers(Yc, Yc + max(1000, int(1e-3 * Yc)), size=n)
Bt, KK, JJ, LL, MU, NP = [], [], [], [], [], []
for Y in Ys:
    Y = int(Y)
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a; psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * g ** (-1 / 6)
    kn, xn, psin = k[nar], xs[nar], psi[nar]
    if kn.size == 0:
        continue
    rn = Y % x2[nar]
    jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    newrun = np.ones(xn.size, dtype=bool); newrun[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) |
                                                         (jn[1:] != jn[:-1]) | (np.diff(xn) != 1))
    start = np.flatnonzero(newrun)
    B = np.add.reduceat(psin, start)
    Bt.append(np.abs(B)); KK.append(kn[start]); JJ.append(jn[start])
    LL.append(np.diff(np.append(start, xn.size)).astype(np.float64))
    MU.append(float((alpha >= a).sum())); NP.append(float(start.size))
Bt, KK, JJ, LL = np.concatenate(Bt), np.concatenate(KK), np.concatenate(JJ), np.concatenate(LL)
jm = np.minimum(JJ % KK, (-JJ) % KK).astype(np.float64)
nY = len(MU); mu = float(np.mean(MU)); P = float(np.mean(NP))
tot = float(Bt.sum()) / nY
res = dict(Y=Yc, X=X, nY=nY, npass=int(Bt.size), mu=round(mu, 2), P=round(P, 2),
           mean_k=round(float(KK.mean()), 3), mean_len=round(float(LL.mean()), 3),
           sumB_per_Y=round(tot, 3), sumB_over_mu=round(tot / mu, 4),
           mean_absB=round(float(Bt.mean()), 4))
cls, run = {}, 0.0
for j in [1, 2, 3, 4, 5, 6, 8, 12, 20, 10 ** 9]:
    lo = j if j == 1 else prev
    m = (jm >= lo) & (jm < j) if j != 1 else (jm == 1)
    prev = j if j == 1 else j
    if j == 1:
        m = (jm == 1)
    if m.sum() > 30:
        share = float(m.sum()) / Bt.size
        mass = float(Bt[m].mean())
        contrib = share * mass * P / mu
        run += contrib
        cls[str(int(lo)) if j == 1 else f"{int(lo)}-{int(j)-1 if j < 10**9 else 'inf'}"] = dict(
            share=round(share, 4), mass=round(mass, 4),
            mass_times_j_over_k=round(float((Bt[m] * jm[m] / KK[m]).mean()), 4),
            contrib_to_sumB_over_mu=round(contrib, 4), nclass=int(m.sum()))
res['by_jmin_class'] = cls
res['sum_of_contribs'] = round(run, 4)
m = jm >= 4
res['bulk_jmin_ge4'] = dict(share=round(float(m.mean()), 4), mass=round(float(Bt[m].mean()), 4),
                            contrib=round(float(m.mean()) * float(Bt[m].mean()) * P / mu, 4))
m2 = jm <= 3
res['coherent_jmin_le3'] = dict(share=round(float(m2.mean()), 4), mass=round(float(Bt[m2].mean()), 4),
                                contrib=round(float(m2.mean()) * float(Bt[m2].mean()) * P / mu, 4))
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
