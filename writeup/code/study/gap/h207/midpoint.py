#!/usr/bin/env python3
"""h207: the weight-phase mechanism. arg G_1(I,j/k) = -2 pi j x_mid/k with x_mid the passage midpoint,
and x_* = sqrt(Y/L) = u/sqrt(L); hence the m=1 term's total phase at Y = u^2 is
2 pi u (2n + j/k)/sqrt(n + j/k). Checks x_mid against u/sqrt(L), and the sign balance of the passage sums."""
import sys, math, json
import numpy as np
Y = int(float(sys.argv[1])); X = int(sys.argv[2])
W = int(1.145 * (Y / (X + 1) ** 3) ** (-1 / 3)) + 3
ks = np.arange(1, W + 1, dtype=np.float64)
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); x2 = xs * xs; xf = xs.astype(np.float64)
alpha = (Y % xs) / xf; beta = (Y % x2) / x2.astype(np.float64); gamma = Y / xf ** 3
kb = np.outer(beta, ks); val = np.outer(gamma, ks * ks) + np.abs(kb - np.rint(kb))
kmin = np.argmin(val, axis=1); mn = val[np.arange(len(xs)), kmin]; k = kmin + 1
u_ = alpha - (1.0 - mn); psi = (u_ - np.floor(u_)) - 0.5
nar = k > 0.44 * gamma ** (-1 / 6)
kn = k[nar].astype(np.int64); jn = np.rint(kn * beta[nar]).astype(np.int64) % kn
nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
xn = xs[nar]; pn = psi[nar]; L = nn + jn / kn
lab = kn * 10 ** 12 + nn * 10 ** 6 + jn
o = np.argsort(lab, kind='stable'); lab_s, x_s, p_s, L_s = lab[o], xn[o], pn[o], L[o]
ed = np.flatnonzero(np.r_[True, lab_s[1:] != lab_s[:-1]])
B = np.add.reduceat(p_s, ed); cnt = np.diff(np.r_[ed, len(lab_s)])
xmid = np.add.reduceat(x_s.astype(float), ed) / cnt
Lp = L_s[ed]
u = math.sqrt(Y)
xstar = u / np.sqrt(Lp)
rel = np.abs(xmid - xstar) / (cnt / 2.0)          # error in units of the half-length
pos = int((B > 0).sum()); neg = int((B < 0).sum())
d = dict(Y=Y, X=X, npass=len(B), u=round(u, 2),
         xmid_vs_xstar_med_rel_halflen=round(float(np.median(rel)), 4),
         xmid_vs_xstar_max_rel_halflen=round(float(rel.max()), 4),
         xmid_med_abs_err=round(float(np.median(np.abs(xmid - xstar))), 3),
         halflen_med=round(float(np.median(cnt / 2.0)), 2),
         signs_pos=pos, signs_neg=neg, sign_imbalance=round((pos - neg) / math.sqrt(len(B)), 3),
         net=round(float(B.sum()), 3), rms=round(float(np.sqrt((B ** 2).sum())), 3),
         sum_abs=round(float(np.abs(B).sum()), 3))
print(json.dumps(d)); json.dump(d, open(f"mid{X}.json", "w"), indent=1)
