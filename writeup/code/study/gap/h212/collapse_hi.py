#!/usr/bin/env python3
"""h212 P5 corrected: passages cover q = floor(|I|/k) complete periods, not one, so Raabe's relation
    sum_{x in one period} psi(z - jx/k) = psi(k z)
gives  B_theta = q_theta psi(k c_0) + (partial-period remainder).
Measure the three-way comparison per Y: C_nar, sum_theta q psi(k c_0), and the exact partial remainder,
to see whether the collapse is a usable reformulation of Theorem N at the passage level.
Usage: collapse.py X out.json Y1 Y2 ..."""
import sys, json
import numpy as np
THR = 0.39

X, out = int(sys.argv[1]), sys.argv[2]
YS = [int(float(a)) for a in sys.argv[3:]]
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
x2 = xs * xs
xf = xs.astype(np.float64)
rows = []
for Y in YS:
    Wk = int(1.145 * (Y / (X + 1) ** 3) ** (-1 / 3)) + 3
    ks_f = np.arange(1, Wk + 1, dtype=np.float64)
    alpha = (Y % xs) / xf
    beta = (Y % x2) / x2.astype(np.float64)
    gamma = Y / xf ** 3
    kb = np.outer(beta, ks_f)
    val = np.outer(gamma, ks_f * ks_f) + np.abs(kb - np.rint(kb))
    kmin = np.argmin(val, axis=1)
    mn = val[np.arange(len(xs)), kmin]
    k = (kmin + 1).astype(np.int64)
    a = 1.0 - mn
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    K0loc = 1.1447 * (1.0 / gamma) ** (1 / 6)
    nar = (k > 0.44 * gamma ** (-1 / 6)) & (k >= THR * K0loc)
    kn = k[nar]; xnar = xs[nar]; psin = psi[nar]
    jn = np.rint(kn * beta[nar]).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    newp = np.ones(len(xnar), bool)
    newp[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1]) | (np.diff(xnar) != 1))
    st = np.flatnonzero(newp); en = np.append(st[1:], len(xnar))
    kp = kn[st]; jp = jn[st]; np_ = nn[st]
    lnI = (en - st).astype(np.int64)
    q = lnI // kp
    L = np_ + jp / kp
    c0 = 2.0 * np.sqrt(Y * L)
    kc0 = kp * c0
    psi_kc0 = (kc0 - np.floor(kc0)) - 0.5
    B = np.add.reduceat(psin, st)
    # exact ideal passage sum and its own q-collapse, to separate the two error sources
    ideal = np.empty(len(st)); rem = np.empty(len(st))
    for idx, (s, e) in enumerate(zip(st, en)):
        xx = xnar[s:e].astype(np.float64)
        z = c0[idx] - jn[s] * xx / kn[s]
        pv = (z - np.floor(z)) - 0.5
        ideal[idx] = pv.sum()
        rem[idx] = pv[q[idx] * kp[idx]:].sum()          # the partial-period tail
    rows.append(dict(Y=Y, Cnar=float(psin.sum()), B=float(B.sum()),
                     qcoll=float((q * psi_kc0).sum()), ideal=float(ideal.sum()),
                     rem=float(rem.sum()), qmean=float(q.mean()), P=int(len(st)),
                     resid_ideal_minus_qcoll=float(ideal.sum() - (q * psi_kc0).sum() - rem.sum())))
C = np.array([r["Cnar"] for r in rows]); I = np.array([r["ideal"] for r in rows])
Q = np.array([r["qcoll"] for r in rows]); R = np.array([r["rem"] for r in rows])
res = dict(n=len(rows), X=X, Y0=YS[0], qmean=float(np.mean([r["qmean"] for r in rows])),
           rms_C=float(np.sqrt((C ** 2).mean())), rms_ideal=float(np.sqrt((I ** 2).mean())),
           rms_qcoll=float(np.sqrt((Q ** 2).mean())), rms_rem=float(np.sqrt((R ** 2).mean())),
           max_abs_resid=float(np.abs([r["resid_ideal_minus_qcoll"] for r in rows]).max()),
           corr_ideal_C=float(np.corrcoef(I, C)[0, 1]), corr_qcoll_ideal=float(np.corrcoef(Q, I)[0, 1]),
           corr_qcoll_C=float(np.corrcoef(Q, C)[0, 1]))
json.dump(dict(summary=res, rows=rows), open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
