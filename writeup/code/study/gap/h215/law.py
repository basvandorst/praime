#!/usr/bin/env python3
"""h215: the constant A in mass = A k/jmin, and the harmonic-sum law for <1/jmin>.
Usage: law.py Y X n seed out.json"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core
Yc, X, n, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
Ys = rng.integers(Yc, Yc + max(1000, int(1e-3 * Yc)), size=n)
A_per_Y, S_per_Y, mu_per_Y, P_per_Y, k_per_Y, inv_per_Y, h_per_Y = [], [], [], [], [], [], []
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
    B = np.abs(np.add.reduceat(psin, st)); K = kn[st].astype(np.float64); J = jn[st]
    jm = np.minimum(J % kn[st], (-J) % kn[st]).astype(np.float64)
    ok = jm >= 1
    A_per_Y.append(float((B[ok] * jm[ok] / K[ok]).mean()))
    S_per_Y.append(float(B.sum())); mu_per_Y.append(float((alpha >= a).sum())); P_per_Y.append(float(st.size))
    k_per_Y.append(float(K.mean())); inv_per_Y.append(float((1.0 / np.maximum(jm, 1)).mean()))
    h_per_Y.append(float((2.0 / K * (np.log(np.maximum(K / 2, 1.5)) + 0.5772)).mean()))
f = lambda v: (float(np.mean(v)), float(np.std(v) / math.sqrt(len(v))))
A, SB, MU, P, KM, INV, HS = map(f, (A_per_Y, S_per_Y, mu_per_Y, P_per_Y, k_per_Y, inv_per_Y, h_per_Y))
K0f = 1.1447 * X / Yc ** (1 / 3)
res = dict(Y=Yc, X=X, nY=len(S_per_Y),
           A_const=[round(A[0], 4), round(A[1], 4)], A_vs_4overpi3=round(A[0] / (4 / math.pi ** 3), 4),
           sumB_over_mu=round(SB[0] / MU[0], 4), P_over_mu=round(P[0] / MU[0], 4),
           mean_k=round(KM[0], 3), inv_jmin=[round(INV[0], 4), round(INV[1], 4)],
           harmonic_pred_inv_jmin=round(HS[0], 4), inv_over_harmonic=round(INV[0] / HS[0], 4),
           law_pred_sumB_over_mu=round(A[0] * (P[0] / MU[0]) * KM[0] * INV[0], 4),
           law_vs_measured=round(A[0] * (P[0] / MU[0]) * KM[0] * INV[0] / (SB[0] / MU[0]), 4),
           K0_foot=round(K0f, 3), ln_K0_foot=round(math.log(K0f), 4),
           const_0189=round((SB[0] / MU[0]) / math.log(K0f), 5))
json.dump(res, open(out, 'w'), indent=1); print(json.dumps(res, indent=1))
