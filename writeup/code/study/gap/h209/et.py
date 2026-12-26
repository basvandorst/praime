#!/usr/bin/env python3
"""h209: the Erdos-Turan harmonics. With the m=1 weights w = |G_1| fixed and the exact phase
u*Psi_x = 2 sqrt(YL) - j x_mid/k, measure R_r = |sum_theta w e(r u Psi_x)| / sum_theta w for r = 1..8
at every Y of a strided sample: these, not the sawtooth's own harmonics, are what Erdos-Turan needs.
Usage: et.py Y0 NY X stride out.json"""
import sys, json, math
import numpy as np
Y0, NY, X, STRIDE, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); x2 = xs * xs; xf = xs.astype(np.float64)
W = int(1.145 * (Y0 / (X + 1) ** 3) ** (-1 / 3)) + 3
ks_f = np.arange(1, W + 1, dtype=np.float64)
RS = list(range(1, 9)); rat = {r: [] for r in RS}
for i in range(NY):
    Y = Y0 + i * STRIDE
    alpha = (Y % xs) / xf; beta = (Y % x2) / x2.astype(np.float64); gamma = Y / xf ** 3
    kb = np.outer(beta, ks_f)
    val = np.outer(gamma, ks_f * ks_f) + np.abs(kb - np.rint(kb))
    kmin = np.argmin(val, axis=1); mn = val[np.arange(len(xs)), kmin]
    k = (kmin + 1).astype(np.int64); a = 1.0 - mn
    nar = k > 0.44 * gamma ** (-1 / 6)
    kn = k[nar]; jn = np.rint(kn * beta[nar]).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64); xnar = xs[nar]
    if len(xnar) == 0: continue
    nr = np.ones(len(xnar), bool)
    nr[1:] = ((kn[1:]!=kn[:-1])|(nn[1:]!=nn[:-1])|(jn[1:]!=jn[:-1])|(np.diff(xnar)!=1))
    st = np.flatnonzero(nr); en = np.append(st[1:], len(xnar))
    ph = -jn * xnar.astype(np.float64) / kn
    g = np.add.reduceat(np.cos(2*np.pi*ph), st) + 1j*np.add.reduceat(np.sin(2*np.pi*ph), st)
    w = np.abs(g)
    xmid = 0.5*(xnar[st].astype(np.float64) + xnar[en-1].astype(np.float64))
    L = nn[st] + jn[st]/kn[st]
    uPsi = 2.0*np.sqrt(Y*L) - jn[st]*xmid/kn[st]
    sw = w.sum()
    for r in RS:
        rat[r].append(abs((w*np.exp(2j*np.pi*r*uPsi)).sum())/sw)
res = dict(Y0=Y0, NY=NY, X=X, stride=STRIDE,
           R_mean={r: round(float(np.mean(rat[r])), 4) for r in RS},
           R_max={r: round(float(np.max(rat[r])), 4) for r in RS})
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1))
