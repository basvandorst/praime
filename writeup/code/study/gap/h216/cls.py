#!/usr/bin/env python3
"""h216: cancellation INSIDE the near-rationality classes jmin = min(j, k-j).

Per Y and per class we form the SIGNED sum S_j = sum B_theta, not only A_j = sum|B_theta|.
R_j = rms_Y(S_j)/sqrt(mean_Y Q_j) is 1 exactly under the random-sign null (E[S^2] = sum B^2).

Usage: cls.py Y X nY seed out.json
"""
import sys, json, math
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

EDGES = [(1, 1), (2, 2), (3, 3), (4, 5), (6, 9), (10, 10 ** 9)]
NAMES = ['1', '2', '3', '4-5', '6-9', '10+']


def passages(Y, xs, x2):
    """Exact minimiser -> narrow passages.  Returns dict or None."""
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    ind = alpha >= a
    nar = k > 0.44 * g ** (-1 / 6)
    kn, xn, psin = k[nar], xs[nar], psi[nar]
    if kn.size == 0:
        return None
    rn = Y % x2[nar]
    jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    newrun = np.ones(xn.size, dtype=bool)
    newrun[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) |
                  (jn[1:] != jn[:-1]) | (np.diff(xn) != 1))
    start = np.flatnonzero(newrun)
    B = np.add.reduceat(psin, start)
    kk, jj = kn[start], jn[start]
    jm = np.minimum(jj % kk, (-jj) % kk)
    ell = np.diff(np.append(start, xn.size)).astype(np.float64)
    return dict(mu=float(ind.sum()), B=B, jm=jm, k=kk, nn=nn[start],
                ell=ell, x0=xn[start], P=float(start.size))


def main():
    Yc, X, nY, seed, out = (int(float(sys.argv[1])), int(sys.argv[2]),
                            int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.01 * Yc), size=nY))
    rows = []
    for Y in Ys:
        d = passages(int(Y), xs, x2)
        if d is None:
            continue
        B, jm = d['B'], d['jm']
        r = dict(mu=d['mu'], P=d['P'], kbar=float(d['k'].mean()),
                 ellbar=float(d['ell'].mean()),
                 A=float(np.abs(B).sum()), S=float(B.sum()), Q=float((B * B).sum()))
        per = []
        for lo, hi in EDGES:
            m = (jm >= lo) & (jm <= hi)
            per.append((int(m.sum()), float(np.abs(B[m]).sum()),
                        float(B[m].sum()), float((B[m] ** 2).sum())))
        r['cls'] = per
        r['Tcls'] = sum(abs(p[2]) for p in per)
        rows.append(r)
    nn = len(rows)
    g = lambda key: np.array([r[key] for r in rows], dtype=float)
    mu, P, A, S, Q, T = g('mu'), g('P'), g('A'), g('S'), g('Q'), g('Tcls')
    kbar = float(g('kbar').mean())
    res = dict(Y=Yc, X=X, nY=nn, mu=round(float(mu.mean()), 2),
               P=round(float(P.mean()), 2), kbar=round(kbar, 3),
               ellbar=round(float(g('ellbar').mean()), 3),
               K0=round(1.1447 * Yc ** (1 / 6), 3),
               K0foot=round(1.1447 * (Yc / (X + 1) ** 3) ** (-1 / 3), 3))
    res['sumB_over_mu'] = round(float((A / mu).mean()), 4)
    res['sumB_over_mu_se'] = round(float((A / mu).std(ddof=1) / math.sqrt(nn)), 4)
    res['rms_Cnar_over_mu'] = round(float(np.sqrt((S ** 2).mean())) / float(mu.mean()), 4)
    res['sup_absCnar_over_mu'] = round(float(np.max(np.abs(S) / mu)), 4)
    res['Tcls_over_mu'] = round(float((T / mu).mean()), 4)
    res['Tcls_over_mu_se'] = round(float((T / mu).std(ddof=1) / math.sqrt(nn)), 4)
    res['sup_Tcls_over_mu'] = round(float(np.max(T / mu)), 4)
    res['Tcls_over_sumB'] = round(float((T / A).mean()), 4)
    res['pred_sqrt_kbar_over_2P'] = round(math.sqrt(kbar / (2 * float(P.mean()))), 4)
    # global random-sign null
    res['R_global'] = round(float(np.sqrt((S ** 2).mean()) / math.sqrt(float(Q.mean()))), 4)
    out_cls = {}
    for i, nm in enumerate(NAMES):
        n_i = np.array([r['cls'][i][0] for r in rows], dtype=float)
        A_i = np.array([r['cls'][i][1] for r in rows], dtype=float)
        S_i = np.array([r['cls'][i][2] for r in rows], dtype=float)
        Q_i = np.array([r['cls'][i][3] for r in rows], dtype=float)
        if n_i.mean() < 3:
            continue
        rmsS = float(np.sqrt((S_i ** 2).mean()))
        sqQ = math.sqrt(float(Q_i.mean()))
        # SE of rms via delta method on S^2
        v = float((S_i ** 2).var(ddof=1) / nn)
        se_rms = 0.5 * math.sqrt(v) / rmsS if rmsS > 0 else float('nan')
        out_cls[nm] = dict(
            n=round(float(n_i.mean()), 2),
            share=round(float(n_i.mean() / P.mean()), 4),
            massA_over_mu=round(float((A_i / mu).mean()), 4),
            mean_absB=round(float((A_i / np.maximum(n_i, 1)).mean()), 4),
            mean_S=round(float(S_i.mean()), 4),
            se_mean_S=round(float(S_i.std(ddof=1) / math.sqrt(nn)), 4),
            rms_S=round(rmsS, 4), se_rms_S=round(se_rms, 4),
            sqrt_meanQ=round(sqQ, 4),
            R=round(rmsS / sqQ, 4),
            se_R=round(se_rms / sqQ, 4),
            rmsS_over_A=round(rmsS / float(A_i.mean()), 4),
            one_over_sqrt_n=round(1 / math.sqrt(float(n_i.mean())), 4),
            exponent=round(-math.log(rmsS / float(A_i.mean())) / math.log(float(n_i.mean())), 4),
        )
    res['classes'] = out_cls
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res, indent=1))


main()
