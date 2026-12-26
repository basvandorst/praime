#!/usr/bin/env python3
"""h215: the law in unfactorised form: E|B| = A' E[k/jmin], E[k/jmin] vs 2c(ln(k/2)+gamma).
Usage: law2.py Y X n seed out.json"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core
Yc, X, n, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
Ys = rng.integers(Yc, Yc + max(1000, int(1e-3 * Yc)), size=n)
E_B, E_R, E_k, MU, P, LN = [], [], [], [], [], []
for Y in Ys:
    Y = int(Y)
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a; psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * g ** (-1 / 6)
    kn, xn, psin = k[nar], xs[nar], psi[nar]
    if kn.size == 0: continue
    rn = Y % x2[nar]
    jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    nr = np.ones(xn.size, dtype=bool); nr[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) |
                                                 (jn[1:] != jn[:-1]) | (np.diff(xn) != 1))
    st = np.flatnonzero(nr)
    B = np.abs(np.add.reduceat(psin, st)); K = kn[st].astype(np.float64)
    jm = np.maximum(np.minimum(jn[st] % kn[st], (-jn[st]) % kn[st]), 1).astype(np.float64)
    E_B.append(float(B.mean())); E_R.append(float((K / jm).mean())); E_k.append(float(K.mean()))
    LN.append(float((2.0 * (np.log(np.maximum(K / 2, 1.5)) + 0.5772)).mean()))
    MU.append(float((alpha >= a).sum())); P.append(float(st.size))
f = lambda v: (float(np.mean(v)), float(np.std(v) / math.sqrt(len(v))))
B, R, KM, L, M, PP = map(f, (E_B, E_R, E_k, LN, MU, P))
K0f = 1.1447 * X / Yc ** (1 / 3)
res = dict(Y=Yc, X=X, nY=len(E_B), E_absB=[round(B[0], 4), round(B[1], 4)],
           E_k_over_jmin=[round(R[0], 4), round(R[1], 4)],
           Aprime=round(B[0] / R[0], 5), Aprime_vs_4overpi3=round((B[0] / R[0]) / (4 / math.pi ** 3), 4),
           harmonic_2lnk=round(L[0], 4), R_over_harmonic=round(R[0] / L[0], 4),
           mean_k=round(KM[0], 3), P_over_mu=round(PP[0] / M[0], 4),
           sumB_over_mu=round(B[0] * PP[0] / M[0], 4),
           ln_K0_foot=round(math.log(K0f), 4),
           const=round(B[0] * PP[0] / M[0] / math.log(K0f), 5))
json.dump(res, open(out, 'w'), indent=1); print(json.dumps(res, indent=1))
