#!/usr/bin/env python3
"""h207 (idea 4): the Theorem N frequency system as a 1-d frequency set in u = sqrt(Y), the focusing
counterexample to any coefficient-blind L^p mean value, and the true-weight control.

Label block copied unchanged from h205/freqs.py (minimiser k, narrow filter, labels (k,n,j), nu = 2 sqrt(n+j/k)),
segmented in x so that the outer product stays small.

Usage: focus.py Y X out.json [--nogrid]
"""
import sys, json, math
import numpy as np

Y = int(float(sys.argv[1])); X = int(sys.argv[2]); out = sys.argv[3]
nogrid = "--nogrid" in sys.argv

# ---------------- labels (h205/freqs.py label block, segmented) ----------------
W = int(1.145 * (Y / (X + 1) ** 3) ** (-1 / 3)) + 3
ks = np.arange(1, W + 1, dtype=np.float64)
k2 = ks * ks
nu_list, lab_list, psi_list = [], [], []
SEG = 20000
for x0 in range(X + 1, 2 * X + 1, SEG):
    x1 = min(x0 + SEG, 2 * X + 1)
    xs = np.arange(x0, x1, dtype=np.int64)
    x2 = xs * xs
    xf = xs.astype(np.float64)
    alpha = (Y % xs) / xf
    beta = (Y % x2) / x2.astype(np.float64)
    gamma = Y / xf ** 3
    kb = np.outer(beta, ks)
    val = np.outer(gamma, k2) + np.abs(kb - np.rint(kb))
    kmin = np.argmin(val, axis=1)
    mn = val[np.arange(len(xs)), kmin]
    k = kmin + 1
    a = 1.0 - mn
    uu = alpha - a
    psi = (uu - np.floor(uu)) - 0.5
    k1 = 0.44 * gamma ** (-1 / 6)
    nar = k > k1
    kn = k[nar].astype(np.int64)
    kbn = kn * beta[nar]
    jn = np.rint(kbn).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    nu_list.append(2.0 * np.sqrt(nn + jn / kn))
    lab_list.append(kn * 10 ** 12 + nn * 10 ** 6 + jn)
    psi_list.append(psi[nar])
    del kb, val
nu_all = np.concatenate(nu_list); lab = np.concatenate(lab_list); psi_all = np.concatenate(psi_list)

# per-passage sums B_theta (the true weights of the narrow sum at this Y)
order = np.argsort(lab, kind="stable")
lab_s, psi_s, nu_s = lab[order], psi_all[order], nu_all[order]
edges = np.flatnonzero(np.r_[True, lab_s[1:] != lab_s[:-1]])
B = np.add.reduceat(psi_s, edges)
nu_pass = nu_s[edges]
npass = len(B)

nu_u = np.unique(np.round(nu_all, 12))
N = len(nu_u)
Lam = float(nu_u.max() - nu_u.min())
u_lo, u_hi = math.sqrt(Y), math.sqrt(2 * Y)
Wlen = u_hi - u_lo
pstar = 2 * math.log(Lam * Wlen) / math.log(N)

res = dict(Y=Y, X=X, eta=round(math.log(X) / math.log(Y) - 1 / 3, 4), N=N, Lambda=round(Lam, 4),
           Wlen=round(Wlen, 2), u_lo=round(u_lo, 2), pstar=round(pstar, 3),
           N_over_Ycbrt=round(N / Y ** (1 / 3), 4), npass=npass,
           sum_abs_B=round(float(np.abs(B).sum()), 3), rms_B=round(float(np.sqrt((B ** 2).sum())), 3),
           net_B=round(float(B.sum()), 3))
res["coherence_true"] = round(abs(res["net_B"]) / res["rms_B"], 3)
res["absB_over_rms"] = round(res["sum_abs_B"] / res["rms_B"], 3)
res["sqrt_npass"] = round(math.sqrt(npass), 3)
res["focus_sup_over_rms"] = round(res["sum_abs_B"] / res["rms_B"], 3)   # what full coherence would give

# ---------------- the focusing vector on the dyadic window ----------------
PS = [2, 2.5, 3, 3.5, 4, 5, 6, 8]
if not nogrid:
    u0 = 0.5 * (u_lo + u_hi)
    step = min(0.05, 0.1 / Lam)
    nu_c = nu_u.astype(np.float64)
    sums = {p: 0.0 for p in PS}
    cnt = 0
    peak = 0.0
    CH = 20000
    ug = np.arange(u_lo, u_hi, step)
    for i in range(0, len(ug), CH):
        uc = ug[i:i + CH]
        ph = np.exp(2j * math.pi * np.outer(uc - u0, nu_c))
        S = np.abs(ph.sum(axis=1))
        peak = max(peak, float(S.max()))
        for p in PS:
            sums[p] += float((S ** p).sum())
        cnt += len(uc)
        del ph, S
    res["grid_step"] = step
    res["grid_n"] = cnt
    res["peak_over_N"] = round(peak / N, 4)
    res["ratio"] = {str(p): round(sums[p] / cnt / N ** (p / 2), 4) for p in PS}
    # predicted focusing floor N^p/(Lambda |W|) / N^(p/2) = N^(p/2)/(Lambda|W|)
    res["ratio_pred_floor"] = {str(p): round(N ** (p / 2) / (Lam * Wlen), 4) for p in PS}
    # crossover p where ratio_p = 2, by log-interpolation
    pl = np.array(PS, float); rl = np.array([sums[p] / cnt / N ** (p / 2) for p in PS])
    above = np.flatnonzero(rl >= 2)
    if len(above) and above[0] > 0:
        i1 = above[0]; i0 = i1 - 1
        t = (math.log(2) - math.log(rl[i0])) / (math.log(rl[i1]) - math.log(rl[i0]))
        res["p_crossover"] = round(float(pl[i0] + t * (pl[i1] - pl[i0])), 3)
    else:
        res["p_crossover"] = None

json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
