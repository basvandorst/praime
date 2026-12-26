#!/usr/bin/env python3
"""h215: where the mass per passage lives - |B| binned by k, by q, by the near-rationality of j/k.
Usage: bins.py Y X n seed out.json"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

Yc, X, n, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
Ys = rng.integers(Yc, Yc + max(1000, int(1e-3 * Yc)), size=n)
K, Q, Bb, J, L, G = [], [], [], [], [], []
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
    jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    newrun = np.ones(xn.size, dtype=bool); newrun[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) |
                                                         (jn[1:] != jn[:-1]) | (np.diff(xn) != 1))
    start = np.flatnonzero(newrun)
    B = np.add.reduceat(psin, start)
    lens = np.diff(np.append(start, xn.size)).astype(np.float64)
    K.append(kn[start]); Q.append(lens / kn[start]); Bb.append(np.abs(B)); J.append(jn[start])
    L.append(lens); G.append(g[nar][start])
K = np.concatenate(K); Q = np.concatenate(Q); Bb = np.concatenate(Bb)
J = np.concatenate(J); L = np.concatenate(L); G = np.concatenate(G)
jmin = np.minimum(J % K, (-J) % K).astype(np.float64)          # near-rationality of the step j/k
s = np.abs(np.sin(np.pi * J / K))                              # |sin(pi j/k)|
res = dict(Y=Yc, X=X, npass=int(Bb.size), mean_absB=round(float(Bb.mean()), 4),
           mean_k=round(float(K.mean()), 3), mean_q=round(float(Q.mean()), 3),
           mean_len=round(float(L.mean()), 3))

def binstat(name, v, edges):
    o = {}
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (v >= lo) & (v < hi)
        if m.sum() > 30:
            o[f"{lo}-{hi}"] = [round(float(Bb[m].mean()), 4), round(float(Bb[m].std() / math.sqrt(m.sum())), 4), int(m.sum())]
    res[name] = o

binstat('absB_by_k', K.astype(float), [3, 4, 5, 6, 8, 10, 13, 16, 20, 25, 32, 40, 60])
binstat('absB_by_q', Q, [1, 1.5, 2, 3, 4, 6, 10, 20, 1e9])
binstat('absB_by_jmin', jmin, [1, 2, 3, 4, 6, 8, 12, 20, 1e9])
binstat('absB_by_invsin', 1.0 / s, [1, 1.2, 1.5, 2, 3, 5, 8, 15, 1e9])
# fits: mean|B| vs ln k on the k-bins
ks = sorted(set(K.tolist()))
rows = [(kk, float(Bb[K == kk].mean()), int((K == kk).sum())) for kk in ks if (K == kk).sum() > 100]
res['per_k'] = [[int(a), round(b, 4), c] for a, b, c in rows]
if len(rows) > 3:
    lk = np.array([math.log(r[0]) for r in rows]); mb = np.array([r[1] for r in rows]); w = np.array([r[2] for r in rows], float)
    A = np.vstack([lk, np.ones_like(lk)]).T
    coef, *_ = np.linalg.lstsq(A * np.sqrt(w)[:, None], mb * np.sqrt(w), rcond=None)
    pred = A @ coef
    res['fit_absB_vs_lnk'] = dict(slope=round(float(coef[0]), 4), intercept=round(float(coef[1]), 4),
                                  max_rel_resid=round(float(np.max(np.abs(pred - mb) / mb)), 4))
    A2 = np.vstack([np.array([r[0] for r in rows], float), np.ones_like(lk)]).T
    c2, *_ = np.linalg.lstsq(A2 * np.sqrt(w)[:, None], mb * np.sqrt(w), rcond=None)
    res['fit_absB_vs_k'] = dict(slope=round(float(c2[0]), 5), intercept=round(float(c2[1]), 4),
                                max_rel_resid=round(float(np.max(np.abs(A2 @ c2 - mb) / mb)), 4))
# correlations
res['corr'] = dict(absB_lnk=round(float(np.corrcoef(Bb, np.log(K.astype(float)))[0, 1]), 4),
                   absB_q=round(float(np.corrcoef(Bb, Q)[0, 1]), 4),
                   absB_invsin=round(float(np.corrcoef(Bb, 1.0 / s)[0, 1]), 4),
                   absB_invjmin=round(float(np.corrcoef(Bb, 1.0 / jmin)[0, 1]), 4),
                   absB_len=round(float(np.corrcoef(Bb, L)[0, 1]), 4))
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
