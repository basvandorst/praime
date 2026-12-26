#!/usr/bin/env python3
"""h215 item A: the mass identity  sum|B_theta| = (1/4) sum_x narrow 1/k_x,
and the three-factor law  sum|B|/mu = (1/4)(N_nar/mu)<1/k>.
Usage: mass.py Y X n seed out.json"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

Yc, X, n, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
# random Y over a short span (no grid, no commensurability), span <= 1e-3 Y as 256's protocol
Ys = rng.integers(Yc, Yc + max(1000, int(1e-3 * Yc)), size=n)

acc = dict(l1B=[], qsum=[], invk=[], Nnar=[], mu=[], P=[], corr=[], meanratio=[], lenmean=[], kmean=[])
kall, qall, ball, jall, lall = [], [], [], [], []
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
    newrun = np.ones(xn.size, dtype=bool)
    newrun[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1]) | (np.diff(xn) != 1))
    start = np.flatnonzero(newrun)
    B = np.add.reduceat(psin, start)
    lens = np.diff(np.append(start, xn.size)).astype(np.float64)
    kth = kn[start].astype(np.float64)
    q = lens / kth
    acc['l1B'].append(float(np.abs(B).sum()))
    acc['qsum'].append(float(q.sum()))                       # = sum_x narrow 1/k_x
    acc['invk'].append(float((1.0 / kn).mean()))             # <1/k> over narrow columns
    acc['Nnar'].append(float(kn.size))
    acc['mu'].append(float((alpha >= a).sum()))
    acc['P'].append(float(start.size))
    acc['lenmean'].append(float(lens.mean()))
    acc['kmean'].append(float(kth.mean()))
    if q.size > 3:
        acc['corr'].append(float(np.corrcoef(np.abs(B), q)[0, 1]))
        acc['meanratio'].append(float((np.abs(B) / q).mean()))
    kall.append(kn); qall.append(q); ball.append(np.abs(B)); jall.append(jn[start]); lall.append(lens)

kall = np.concatenate(kall); qall = np.concatenate(qall); ball = np.concatenate(ball)
jall = np.concatenate(jall); lall = np.concatenate(lall)
m = {kk: (float(np.mean(v)), float(np.std(v) / math.sqrt(max(1, len(v))))) for kk, v in acc.items()}
K0_top, K0_foot = 1.1447 * (2 * X) / Yc ** (1 / 3), 1.1447 * X / Yc ** (1 / 3)
k1_top = 0.44 * (Yc / (2 * X) ** 3) ** (-1 / 6)
k1_foot = 0.44 * (Yc / X ** 3) ** (-1 / 6)
sumB, qs = m['l1B'][0], m['qsum'][0]
res = dict(Y=Yc, X=X, n=int(n), nY=len(acc['mu']),
           K0_top=round(K0_top, 3), K0_foot=round(K0_foot, 3),
           k1_top=round(k1_top, 3), k1_foot=round(k1_foot, 3),
           mu=[round(m['mu'][0], 2), round(m['mu'][1], 2)],
           Nnar=[round(m['Nnar'][0], 1), round(m['Nnar'][1], 1)],
           P=[round(m['P'][0], 2), round(m['P'][1], 2)],
           sum_l1B=[round(sumB, 3), round(m['l1B'][1], 3)],
           sum_invk=[round(qs, 3), round(m['qsum'][1], 3)],
           ratio_l1B_over_quarter_invk=round(sumB / (0.25 * qs), 4),
           corr_absB_q=[round(m['corr'][0], 4), round(m['corr'][1], 4)],
           mean_absB_over_q=[round(m['meanratio'][0], 4), round(m['meanratio'][1], 4)],
           mean_absB=round(float(ball.mean()), 4),
           mean_len=round(m['lenmean'][0], 3), mean_k_passage=round(m['kmean'][0], 3),
           invk_narrow=[round(m['invk'][0], 5), round(m['invk'][1], 5)],
           l1B_over_mu=round(sumB / m['mu'][0], 4),
           three_factor=round(0.25 * (m['Nnar'][0] / m['mu'][0]) * m['invk'][0], 4),
           Nnar_over_mu=round(m['Nnar'][0] / m['mu'][0], 3),
           implied_log_top=round(m['invk'][0] * K0_top, 4),
           ln_K0_top=round(math.log(K0_top), 4), ln_K0_foot=round(math.log(K0_foot), 4),
           ln_K0_over_k1_top=round(math.log(K0_top / k1_top), 4),
           unif_pred_invk=round(math.log(K0_top / k1_top) / (K0_top - k1_top), 5),
           P3_ratio=round(m['invk'][0] * (K0_top - k1_top) / math.log(K0_top / k1_top), 4),
           const_vs_lnK0foot=round(0.25 * (m['Nnar'][0] / m['mu'][0]) * m['invk'][0] / math.log(K0_foot), 5),
           npass=int(ball.size))
# k-histogram over narrow columns, and |B|/q by q-bin
hk = np.bincount(kall, minlength=int(kall.max()) + 1).astype(float)
res['k_hist'] = {str(i): round(float(hk[i] / hk.sum()), 5) for i in range(1, len(hk)) if hk[i] > 0}
qb = [(2, 3), (3, 4), (4, 6), (6, 10), (10, 1e9)]
res['absB_over_q_by_qbin'] = {f"{lo}-{hi}": [round(float((ball[(qall >= lo) & (qall < hi)] / qall[(qall >= lo) & (qall < hi)]).mean()), 4),
                                             int(((qall >= lo) & (qall < hi)).sum())]
                              for lo, hi in qb if ((qall >= lo) & (qall < hi)).sum() > 20}
res['mean_q'] = round(float(qall.mean()), 4)
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'k_hist'}, indent=1))
