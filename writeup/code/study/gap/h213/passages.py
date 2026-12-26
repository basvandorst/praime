#!/usr/bin/env python3
"""h213: where the logarithm in sum|B_theta|/mu lives - passage count, length and mass.
Usage: passages.py Y X n seed out.json"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

Yc, X, n, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
Ys = rng.integers(Yc, int(Yc * 1.1), size=n)
nar_frac, plen, pabs, pmax, nP, nV = [], [], [], [], [], []
for Y in Ys:
    Y = int(Y)
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * g ** (-1 / 6)
    kn = k[nar]
    if kn.size == 0:
        continue
    rn = Y % x2[nar]
    jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    xn = xs[nar]
    newrun = np.ones(xn.size, dtype=bool)
    newrun[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1]) | (np.diff(xn) != 1))
    start = np.flatnonzero(newrun)
    B = np.add.reduceat(psi[nar], start)
    lens = np.diff(np.append(start, xn.size))
    nar_frac.append(kn.size / xs.size)
    plen.append(lens.mean()); pabs.append(np.abs(B).mean()); pmax.append(np.abs(B).max())
    nP.append(start.size); nV.append(float((alpha >= a).sum()))
lnY = math.log(Yc)
res = dict(Y=Yc, X=X, n=n, lnY=round(lnY, 3),
           narrow_frac=round(float(np.mean(nar_frac)), 4),
           n_narrow_cols=round(float(np.mean(nar_frac)) * xs.size, 1),
           P=round(float(np.mean(nP)), 2), V=round(float(np.mean(nV)), 2),
           mean_passage_len=round(float(np.mean(plen)), 3),
           mean_abs_B=round(float(np.mean(pabs)), 4),
           mean_abs_B_over_lnY=round(float(np.mean(pabs)) / lnY, 5),
           max_abs_B=round(float(np.mean(pmax)), 3),
           sumB_over_V=round(float(np.mean(pabs)) * float(np.mean(nP)) / float(np.mean(nV)), 4))
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
