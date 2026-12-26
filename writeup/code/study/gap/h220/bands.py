#!/usr/bin/env python3
"""h220: per-Y band sums over passages and over x-contiguous RUNS.

Per Y we record, for every k-band: the signed sum S, the energy Q = sum B^2, the l^1 mass
A = sum|B|, and the count -- separately for passages (key: own k) and for runs (keys: the k of the
first passage, and the length-weighted mean k).  Also the global S, Q, A and V'.

Everything scale-free is divided by Y^(1/3) at the analysis stage, not here.

Usage: bands.py Y nY seed out.npz
"""
import sys, math
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

K_EDGES = [(1, 9), (10, 19), (20, 29), (30, 49), (50, 10 ** 9)]
K_NAMES = ['k<10', 'k10-19', 'k20-29', 'k30-49', 'k50+']
NB = len(K_EDGES)


def one(Y, xs, x2):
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
    gap = np.diff(xn) != 1
    newp = np.ones(xn.size, dtype=bool)
    newp[1:] = (kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1]) | gap
    sp = np.flatnonzero(newp)
    Bp = np.add.reduceat(psin, sp)
    kp = kn[sp]
    lp = np.diff(np.append(sp, xn.size)).astype(np.float64)
    newr = np.ones(xn.size, dtype=bool)
    newr[1:] = gap
    sr = np.flatnonzero(newr)
    Br = np.add.reduceat(psin, sr)
    # which run each passage belongs to
    ridx = np.searchsorted(sr, sp, side='right') - 1
    nrun = sr.size
    kfirst = np.zeros(nrun, dtype=np.int64)
    first_seen = np.zeros(nrun, dtype=bool)
    for i in range(sp.size):          # passages are in x order, so the first wins
        r = ridx[i]
        if not first_seen[r]:
            kfirst[r] = kp[i]
            first_seen[r] = True
    wsum = np.bincount(ridx, weights=lp, minlength=nrun)
    kw = np.bincount(ridx, weights=lp * kp, minlength=nrun) / np.maximum(wsum, 1e-30)
    out = dict(V=float(ind.sum()), P=float(sp.size), NR=float(nrun),
               Sg=float(Bp.sum()), Qg=float((Bp * Bp).sum()), Ag=float(np.abs(Bp).sum()),
               Ar=float(np.abs(Br).sum()), Qr=float((Br * Br).sum()),
               kbar=float(kp.mean()), ellbar=float(lp.mean()))
    for tag, Bv, kv in (('p', Bp, kp), ('rf', Br, kfirst), ('rw', Br, kw)):
        S = np.zeros(NB); Q = np.zeros(NB); A = np.zeros(NB); C = np.zeros(NB)
        for b, (lo, hi) in enumerate(K_EDGES):
            m = (kv >= lo) & (kv <= hi)
            if m.any():
                bb = Bv[m]
                S[b] = bb.sum(); Q[b] = (bb * bb).sum(); A[b] = np.abs(bb).sum(); C[b] = bb.size
        out[tag + '_S'] = S; out[tag + '_Q'] = Q; out[tag + '_A'] = A; out[tag + '_C'] = C
    return out


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    rows = []
    for Y in Ys:
        d = one(int(Y), xs, x2)
        if d is not None:
            d['Y'] = float(Y)
            rows.append(d)
    keys_scalar = ['Y', 'V', 'P', 'NR', 'Sg', 'Qg', 'Ag', 'Ar', 'Qr', 'kbar', 'ellbar']
    res = {k: np.array([r[k] for r in rows]) for k in keys_scalar}
    for tag in ('p', 'rf', 'rw'):
        for q in ('S', 'Q', 'A', 'C'):
            res[tag + '_' + q] = np.stack([r[tag + '_' + q] for r in rows])
    K0 = 1.1447 * (Yc / (X + 1.0) ** 3) ** (-1 / 3)
    res['meta'] = np.array([Yc, X, len(rows), K0, math.log(K0),
                            0.2 * Yc / max(len(rows), 1), 0.692543 * Yc ** (1 / 3)])
    np.savez(out, **res)
    print(f"Y={Yc:.3g} X={X} nY={len(rows)} K0_foot={K0:.4f} lnK0={math.log(K0):.4f} "
          f"spacing={0.2*Yc/max(len(rows),1):.3g} L={0.692543*Yc**(1/3):.1f} "
          f"V={res['V'].mean():.1f} P={res['P'].mean():.1f} NR={res['NR'].mean():.1f}")


main()
