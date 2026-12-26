#!/usr/bin/env python3
"""h204: the tilted sum C, the narrow sum S and the model count V' at consecutive Y on one block.
Per Y the exact minimiser (k, a_x) is recomputed; outputs arrays over Y plus per-step crossing diagnostics.
Usage: window.py Y0 NY X out.npz"""
import sys, numpy as np

Y0, NY, X = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
out = sys.argv[4]
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
x2 = xs * xs
xf = xs.astype(np.float64)
gamma = Y0 / xf ** 3            # changes by 1e-3 relative over the sample; recomputed per Y below anyway
W = int(1.145 * (Y0 / (X + 1) ** 3) ** (-1 / 3)) + 3
ks = np.arange(1, W + 1, dtype=np.float64)
k2 = ks * ks
LN2 = float(np.sum(1.0 / xf))

C = np.empty(NY); S = np.empty(NY); Vp = np.empty(NY); M = np.empty(NY); Sm = np.empty(NY)
Nnar = np.empty(NY, dtype=np.int64)
n_wrap = np.zeros(NY, dtype=np.int64); n_up = np.zeros(NY, dtype=np.int64); n_thr = np.zeros(NY, dtype=np.int64)
n_thr_signed = np.zeros(NY, dtype=np.int64)
prev = None
for i in range(NY):
    Y = Y0 + i
    alpha = (Y % xs) / xf
    beta = (Y % x2) / x2.astype(np.float64)
    gamma = Y / xf ** 3
    kb = np.outer(beta, ks)
    val = np.outer(gamma, k2) + np.abs(kb - np.rint(kb))
    kmin = np.argmin(val, axis=1)
    mn = val[np.arange(len(xs)), kmin]
    k = kmin + 1
    a = 1.0 - mn
    u = alpha - a
    psi = (u - np.floor(u)) - 0.5
    L = (alpha >= a)
    k1 = 0.44 * gamma ** (-1 / 6)
    nar = k > k1
    C[i] = psi.sum(); S[i] = psi[nar].sum(); Vp[i] = L.sum()
    kbn = k[nar] * beta[nar]
    jn = np.rint(kbn).astype(np.int64) % k[nar]
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / k[nar]).astype(np.int64)
    Nnar[i] = len(np.unique(k[nar].astype(np.int64) * 10**12 + nn * 10**6 + jn))   # narrow passages
    M[i] = np.sum(alpha - 0.5)
    Sm[i] = np.sum(mn)           # sum of h_gamma(beta'): the smooth-cell piece before subtracting rho
    if prev is not None:
        alpha_p, a_p, L_p = prev
        wrap = (Y % xs) == 0
        up = (~wrap) & (alpha_p < a_p) & (alpha >= a_p)        # alpha crossed the frozen threshold
        changed = L != L_p
        thr = changed & ~wrap & ~up
        n_wrap[i] = wrap.sum(); n_up[i] = up.sum(); n_thr[i] = thr.sum()
        n_thr_signed[i] = int(L[thr].sum()) - int(L_p[thr].sum())
    prev = (alpha, a, L)
np.savez(out, Y0=Y0, X=X, C=C, S=S, Vp=Vp, M=M, Sm=Sm, Nnar=Nnar, LN2=LN2,
         n_wrap=n_wrap, n_up=n_up, n_thr=n_thr, n_thr_signed=n_thr_signed)
print(out, 'done', 'N_narrow mean', Nnar.mean(), 'LN2', LN2)
