#!/usr/bin/env python3
"""h221 independent check: brute-force minimiser, no core.py, no runs.py.

Recomputes: sum|B_run|/mu, the ell-exponent of |B_run|, corr(B_left,B_right) at a random
interior cut, R_in = sqrt(sum B_run^2 / sum B_pass^2), and sum ell^(1/3)/Y^(1/3).
"""
import sys, json, math
import numpy as np


def main():
    Yc, nY, seed = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3])
    X = int(math.isqrt(Yc) // 2)
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); x2 = xs * xs
    xf = xs.astype(np.float64)
    kmax = int(4.0 * (Yc / (X + 1.0) ** 3) ** (-1 / 3)) + 10
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    AB, MU, EXP, CL, CR, QR, QP, SL = [], [], [], [], [], [], [], []
    capfail = 0
    for Y in Ys:
        Y = int(Y)
        g = Y / xf ** 3.0
        r = Y % x2
        alpha = (Y % xs) / xf
        best = np.full(xs.shape, np.inf); kb = np.zeros(xs.shape, dtype=np.int64)
        for k in range(1, kmax + 1):
            t = ((k * r) % x2) / x2.astype(np.float64)
            val = (k * k) * g + np.minimum(t, 1.0 - t)
            upd = val < best
            best = np.where(upd, val, best); kb = np.where(upd, k, kb)
        if not np.all((kmax * kmax) * g >= best):
            capfail += 1
        a = 1.0 - best
        tt = alpha - a
        psi = (tt - np.floor(tt)) - 0.5
        ind = alpha >= a
        nar = kb > 0.44 * g ** (-1 / 6)
        kn, xn, psin = kb[nar], xs[nar], psi[nar]
        rn = Y % x2[nar]
        jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
        nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
        gap = np.diff(xn) != 1
        newp = np.ones(xn.size, bool)
        newp[1:] = (kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1]) | gap
        newr = np.ones(xn.size, bool); newr[1:] = gap
        sp, sr = np.flatnonzero(newp), np.flatnonzero(newr)
        Bp = np.add.reduceat(psin, sp); Br = np.add.reduceat(psin, sr)
        ends = np.append(sr[1:], xn.size); ell = (ends - sr).astype(np.float64)
        cs = np.concatenate(([0.0], np.cumsum(psin)))
        cut = np.minimum(np.maximum(sr + 1 + np.floor(rng.random(sr.size) *
              np.maximum(ell - 1.0, 1.0)).astype(np.int64), sr + 1), ends - 1)
        AB.append(np.abs(Br).sum()); MU.append(float(ind.sum()))
        QR.append((Br * Br).sum()); QP.append((Bp * Bp).sum())
        SL.append((ell ** (1 / 3)).sum())
        CL.append(cs[cut] - cs[sr]); CR.append(cs[ends] - cs[cut])
        m = ell >= 2
        if m.sum() > 10:
            A = np.vstack([np.log(ell[m]), np.ones(int(m.sum()))]).T
            EXP.append(np.linalg.lstsq(A, np.log(np.maximum(np.abs(Br[m]), 1e-12)),
                                       rcond=None)[0][0])
    AB, MU, QR, QP, SL = map(np.array, (AB, MU, QR, QP, SL))
    CLa, CRa = np.concatenate(CL), np.concatenate(CR)
    n = AB.size
    K0 = 1.1447 * (Yc / (X + 1.0) ** 3) ** (-1 / 3)
    res = dict(Y=Yc, X=X, nY=n, kmax=kmax, cap_failures=capfail, K0=round(K0, 4),
               A_run_over_mu=[round(float((AB / MU).mean()), 5),
                              round(float((AB / MU).std(ddof=1) / math.sqrt(n)), 5)],
               ell_exponent=[round(float(np.mean(EXP)), 4),
                             round(float(np.std(EXP, ddof=1) / math.sqrt(len(EXP))), 4)],
               corr_BL_BR=round(float(np.corrcoef(CLa, CRa)[0, 1]), 4),
               R_in=round(float(math.sqrt(QR.sum() / QP.sum())), 4),
               sum_ell13_over_Y13=round(float(SL.mean() / Yc ** (1 / 3)), 5),
               mass_per_run_over_lnK0=round(float(AB.mean() / len(CL[0]) / math.log(K0)), 4)
               if False else None)
    print(json.dumps(res))
    json.dump(res, open(f'v{Yc:.0e}.json', 'w'), indent=1)


main()
