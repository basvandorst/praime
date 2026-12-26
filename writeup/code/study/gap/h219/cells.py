#!/usr/bin/env python3
"""h219: is section 259's sub-null R_{10+} carried by jm (near-rationality) or by k (tail)?

One pass per Y collects, for every cell of three partitions (jm class, absolute k band,
relative k/K0 band) and for the 2-way split (k>=20) x (jm>=10):
    n, sum B, sum|B|, sum B^2, adjacent-pair product sum, and descriptive means.
R_cell = rms_Y(S)/sqrt(mean_Y Q) is 1 under the random-sign null; R_perm is the same statistic
with the signs permuted inside the cell (estimator sanity, P0).

Usage: cells.py Y nY seed out.json
"""
import sys, json, math
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

JM_EDGES = [(1, 1), (2, 2), (3, 3), (4, 5), (6, 9), (10, 10 ** 9)]
JM_NAMES = ['jm1', 'jm2', 'jm3', 'jm4-5', 'jm6-9', 'jm10+']
K_EDGES = [(1, 9), (10, 19), (20, 29), (30, 49), (50, 10 ** 9)]
K_NAMES = ['k<10', 'k10-19', 'k20-29', 'k30-49', 'k50+']
REL_EDGES = [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 10.0)]
REL_NAMES = ['kK0<.25', 'kK0.25-.5', 'kK0.5-.75', 'kK0>.75']
TWO_NAMES = ['k>=20,jm<10', 'k>=20,jm>=10', 'k<20,jm<10']


def passages(Y, xs, x2):
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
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
    return dict(B=B, jm=jm, k=kk, ell=ell, x0=xn[start].astype(np.float64),
                P=float(start.size))


def cell_stats(B, sel, rng):
    """n, S, A, Q, adjacent-pair sum, permuted S, for one cell (passages in x-order)."""
    b = B[sel]
    n = b.size
    if n == 0:
        return (0, 0.0, 0.0, 0.0, 0.0, 0, 0.0)
    adj = float((b[:-1] * b[1:]).sum()) if n > 1 else 0.0
    sgn = rng.choice([-1.0, 1.0], size=n)
    return (n, float(b.sum()), float(np.abs(b).sum()), float((b * b).sum()),
            adj, max(n - 1, 0), float((np.abs(b) * sgn).sum()))


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    K0 = 1.1447 * Yc ** (1 / 6)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    cells = {}
    names = (JM_NAMES + K_NAMES + REL_NAMES + TWO_NAMES)
    for nm in names:
        cells[nm] = []
    glob = []
    desc = {nm: [] for nm in names}
    for Y in Ys:
        d = passages(int(Y), xs, x2)
        if d is None:
            continue
        B, jm, k, ell, x0 = d['B'], d['jm'], d['k'], d['ell'], d['x0']
        q = np.floor(ell / k)
        sels = []
        for lo, hi in JM_EDGES:
            sels.append((jm >= lo) & (jm <= hi))
        for lo, hi in K_EDGES:
            sels.append((k >= lo) & (k <= hi))
        for lo, hi in REL_EDGES:
            r = k / K0
            sels.append((r >= lo) & (r < hi))
        sels.append((k >= 20) & (jm < 10))
        sels.append((k >= 20) & (jm >= 10))
        sels.append((k < 20) & (jm < 10))
        for nm, sel in zip(names, sels):
            cells[nm].append(cell_stats(B, sel, rng))
            if sel.sum():
                desc[nm].append((float(k[sel].mean()), float((x0[sel] / X).mean()),
                                 float((ell[sel] / k[sel]).mean()),
                                 float((q[sel] == 0).mean()),
                                 float(np.abs(B[sel]).mean())))
        glob.append((d['P'], float(k.mean()), float((x0 / X).mean()),
                     float((ell / k).mean()), float((q == 0).mean()),
                     float(np.abs(B).mean()), float(np.abs(B).sum()),
                     float(B.sum()), float((B * B).sum())))
    nn = len(glob)
    G = np.array(glob)
    res = dict(Y=Yc, X=X, nY=nn, K0=round(K0, 3),
               P=round(float(G[:, 0].mean()), 2), kbar=round(float(G[:, 1].mean()), 3),
               x0_over_X=round(float(G[:, 2].mean()), 4),
               ell_over_k=round(float(G[:, 3].mean()), 3),
               frac_q0=round(float(G[:, 4].mean()), 4),
               mean_absB=round(float(G[:, 5].mean()), 4),
               sumB=round(float(G[:, 6].mean()), 2),
               R_global=round(float(np.sqrt((G[:, 7] ** 2).mean()) /
                                    math.sqrt(float(G[:, 8].mean()))), 4))
    outc = {}
    for nm in names:
        a = np.array(cells[nm], dtype=float)
        nbar = float(a[:, 0].mean())
        if nbar < 3:
            continue
        S, A, Q, ADJ, NADJ, SP = (a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5], a[:, 6])
        rms = float(np.sqrt((S ** 2).mean()))
        meanQ = float(Q.mean())
        se_rms = 0.5 * math.sqrt(float((S ** 2).var(ddof=1) / nn)) / rms if rms > 0 else float('nan')
        rmsp = float(np.sqrt((SP ** 2).mean()))
        se_rmsp = 0.5 * math.sqrt(float((SP ** 2).var(ddof=1) / nn)) / rmsp if rmsp > 0 else float('nan')
        R = rms / math.sqrt(meanQ)
        offdiag = (float((S ** 2).mean()) - meanQ) / meanQ
        adj_part = 2 * float(ADJ.mean()) / meanQ
        npairs = nbar * (nbar - 1) / 2
        dd = np.array(desc[nm], dtype=float) if desc[nm] else np.zeros((1, 5))
        outc[nm] = dict(
            n=round(nbar, 2), share_n=round(nbar / float(G[:, 0].mean()), 4),
            massA_over_sumB=round(float((A / G[:, 6]).mean()), 4),
            R=round(R, 4), se_R=round(se_rms / math.sqrt(meanQ), 4),
            R_perm=round(rmsp / math.sqrt(meanQ), 4),
            se_R_perm=round(se_rmsp / math.sqrt(meanQ), 4),
            offdiag_over_Q=round(offdiag, 4),
            adj_over_Q=round(adj_part, 4),
            adj_share_of_offdiag=round(adj_part / offdiag, 3) if abs(offdiag) > 1e-9 else None,
            mean_pair_corr=round(offdiag / (2 * npairs), 6) if npairs > 0 else None,
            adj_pair_corr=round(adj_part / (2 * max(float(NADJ.mean()), 1e-9)), 6),
            kbar=round(float(dd[:, 0].mean()), 3), x0_over_X=round(float(dd[:, 1].mean()), 4),
            ell_over_k=round(float(dd[:, 2].mean()), 3), frac_q0=round(float(dd[:, 3].mean()), 4),
            mean_absB=round(float(dd[:, 4].mean()), 4),
        )
    res['cells'] = outc
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res, indent=1))


main()
