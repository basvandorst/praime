#!/usr/bin/env python3
"""h221: the run-level law.  Per-run data for x-contiguous runs of narrow columns.

Per Y: the narrow set, its maximal x-contiguous runs, the passages inside each run, the
non-narrow clusters that cut the runs, and the random/mid interior split of every run.

Reference minimiser: h213/core.minim (= h210/safe.py to 7.1e-15).

Usage: runs.py Y nY seed out.npz
"""
import sys, math
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core


def one(Y, xs, x2, rng):
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    ind = alpha >= a
    nar = k > 0.44 * g ** (-1 / 6)
    if not nar.any():
        return None
    kn, xn, psin = k[nar], xs[nar], psi[nar]
    rn = Y % x2[nar]
    jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    jmin = np.minimum(jn % kn, (-jn) % kn).astype(np.float64)
    jmin = np.maximum(jmin, 1.0)

    gap = np.diff(xn) != 1
    newp = np.ones(xn.size, bool); newp[1:] = (kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1]) | gap
    newr = np.ones(xn.size, bool); newr[1:] = gap
    sp, sr = np.flatnonzero(newp), np.flatnonzero(newr)
    Bp = np.add.reduceat(psin, sp)
    Br = np.add.reduceat(psin, sr)
    kp = kn[sp].astype(np.float64)
    jp = jmin[sp]
    lp = np.diff(np.append(sp, xn.size)).astype(np.float64)
    ridx = np.searchsorted(sr, sp, side='right') - 1
    nrun = sr.size
    ends = np.append(sr[1:], xn.size)                      # one past the last column of each run
    ell = (ends - sr).astype(np.float64)

    # cumulative psi for fast interior splits
    cs = np.concatenate(([0.0], np.cumsum(psin)))
    # uniformly random interior cut and the midpoint cut
    cutr = sr + 1 + np.floor(rng.random(nrun) * np.maximum(ell - 1.0, 1.0)).astype(np.int64)
    cutr = np.minimum(np.maximum(cutr, sr + 1), ends - 1)
    cutm = sr + np.maximum((ell // 2).astype(np.int64), 1)
    cutm = np.minimum(cutm, ends - 1)
    BL = cs[cutr] - cs[sr]; BR = cs[ends] - cs[cutr]
    BLm = cs[cutm] - cs[sr]; BRm = cs[ends] - cs[cutm]

    npass = np.bincount(ridx, minlength=nrun).astype(np.float64)
    A_in = np.bincount(ridx, weights=np.abs(Bp), minlength=nrun)
    Q_in = np.bincount(ridx, weights=Bp * Bp, minlength=nrun)
    law_in = np.bincount(ridx, weights=0.1290 * kp / jp, minlength=nrun)   # 258's law, summed
    kmax = np.zeros(nrun); kmean = np.zeros(nrun)
    np.maximum.at(kmax, ridx, kp)
    kmean = np.bincount(ridx, weights=lp * kp, minlength=nrun) / np.maximum(
        np.bincount(ridx, weights=lp, minlength=nrun), 1e-30)
    psi_first = psin[sr]; psi_last = psin[ends - 1]

    # non-narrow clusters (what cuts the runs)
    xnn = xs[~nar]
    if xnn.size:
        gnn = np.diff(xnn) != 1
        snn = np.flatnonzero(np.concatenate(([True], gnn)))
        cl = np.diff(np.append(snn, xnn.size)).astype(np.float64)
    else:
        cl = np.array([0.0])

    glob = dict(Y=float(Y), V=float(ind.sum()), Cnar=float(psin.sum()), NN=float(xn.size),
                NR=float(nrun), P=float(sp.size), Ap=float(np.abs(Bp).sum()),
                Ar=float(np.abs(Br).sum()), Qp=float((Bp * Bp).sum()), Qr=float((Br * Br).sum()),
                nclu=float(cl.size), clubar=float(cl.mean()), nnn=float(xnn.size),
                law_tot=float((0.1290 * kp / jp).sum()), kbar=float(kp.mean()))
    per = dict(Br=Br, ell=ell, npass=npass, A_in=A_in, Q_in=Q_in, law_in=law_in,
               kmax=kmax, kmean=kmean, pf=psi_first, pl=psi_last,
               BL=BL, BR=BR, BLm=BLm, BRm=BRm, x0=xn[sr].astype(np.float64))
    return glob, per


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    G, PER, owner = [], [], []
    for i, Y in enumerate(Ys):
        r = one(int(Y), xs, x2, rng)
        if r is None:
            continue
        g, p = r
        G.append(g); PER.append(p); owner.append(np.full(p['Br'].size, len(G) - 1.0))
    res = {k: np.array([g[k] for g in G]) for k in G[0]}
    for key in PER[0]:
        res['r_' + key] = np.concatenate([p[key] for p in PER])
    res['r_owner'] = np.concatenate(owner)
    K0 = 1.1447 * (Yc / (X + 1.0) ** 3) ** (-1 / 3)
    res['meta'] = np.array([Yc, X, len(G), K0, math.log(K0), Yc ** (1 / 3), seed])
    np.savez(out, **res)
    print(f"Y={Yc:.3g} X={X} nY={len(G)} K0={K0:.3f} lnK0={math.log(K0):.4f} "
          f"V={res['V'].mean():.1f} Nnar={res['NN'].mean():.1f} NR={res['NR'].mean():.2f} "
          f"P={res['P'].mean():.1f} Ar/mu={(res['Ar']/res['V']).mean():.5f} "
          f"Ap/mu={(res['Ap']/res['V']).mean():.5f} ellbar={res['r_ell'].mean():.1f} "
          f"nclu={res['nclu'].mean():.2f} clubar={res['clubar'].mean():.2f} nnn={res['nnn'].mean():.1f}")


main()
