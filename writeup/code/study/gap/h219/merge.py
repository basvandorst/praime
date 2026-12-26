#!/usr/bin/env python3
"""h219: is the sub-null the passage PARTITION splitting coherent sawtooth runs?

Passages are maximal runs of consecutive narrow x with equal (k, n, j).  Blocks are maximal runs
of consecutive narrow x, ignoring (k, n, j) changes -- so a block is one or more x-contiguous
passages glued back together.  If the sub-null of the high-k cells is the splitting, then R
computed on blocks returns to 1 while R on passages stays below it, on the same data and the same
Y sample.  Cells are k-bands, keyed by the k of the FIRST passage of the block (and for passages,
by their own k), so the two are comparable.

Usage: merge.py Y nY seed out.json
"""
import sys, json, math
import numpy as np

sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

K_EDGES = [(1, 9), (10, 19), (20, 29), (30, 49), (50, 10 ** 9)]
K_NAMES = ['k<10', 'k10-19', 'k20-29', 'k30-49', 'k50+']


def both(Y, xs, x2):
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
    gap = np.diff(xn) != 1
    # passages: any of (k, n, j) changes, or a gap in x
    newp = np.ones(xn.size, dtype=bool)
    newp[1:] = (kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1]) | gap
    sp = np.flatnonzero(newp)
    Bp = np.add.reduceat(psin, sp)
    kp = kn[sp]
    # blocks: only a gap in x
    newb = np.ones(xn.size, dtype=bool)
    newb[1:] = gap
    sb = np.flatnonzero(newb)
    Bb = np.add.reduceat(psin, sb)
    kb = kn[sb]
    npass_in_block = np.diff(np.append(np.searchsorted(sp, sb), sp.size))
    return dict(Bp=Bp, kp=kp, Bb=Bb, kb=kb, nib=npass_in_block.astype(np.float64))


def agg(rows, idx_S, idx_Q, nn):
    S = np.array([r[idx_S] for r in rows], dtype=float)
    Q = np.array([r[idx_Q] for r in rows], dtype=float)
    rms = float(np.sqrt((S ** 2).mean()))
    mq = float(Q.mean())
    if rms <= 0 or mq <= 0:
        return None, None
    se = 0.5 * math.sqrt(float((S ** 2).var(ddof=1) / nn)) / rms
    return rms / math.sqrt(mq), se / math.sqrt(mq)


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    rows = {nm: [] for nm in K_NAMES}
    nib, npb = [], []
    for Y in Ys:
        d = both(int(Y), xs, x2)
        if d is None:
            continue
        nib.append(float(d['nib'].mean()))
        npb.append((float(d['Bp'].size), float(d['Bb'].size)))
        for nm, (lo, hi) in zip(K_NAMES, K_EDGES):
            mp = (d['kp'] >= lo) & (d['kp'] <= hi)
            mb = (d['kb'] >= lo) & (d['kb'] <= hi)
            bp, bb = d['Bp'][mp], d['Bb'][mb]
            rows[nm].append((float(bp.sum()), float((bp * bp).sum()), int(bp.size),
                             float(bb.sum()), float((bb * bb).sum()), int(bb.size)))
    nn = len(nib)
    res = dict(Y=Yc, X=X, nY=nn,
               passages_per_block=round(float(np.mean(nib)), 3),
               n_passages=round(float(np.mean([p[0] for p in npb])), 1),
               n_blocks=round(float(np.mean([p[1] for p in npb])), 1), cells={})
    for nm in K_NAMES:
        r = rows[nm]
        npass = float(np.mean([x[2] for x in r]))
        nblk = float(np.mean([x[5] for x in r]))
        if npass < 3:
            continue
        Rp, sp_ = agg(r, 0, 1, nn)
        Rb, sb_ = agg(r, 3, 4, nn)
        if Rp is None or Rb is None:
            continue
        res['cells'][nm] = dict(n_pass=round(npass, 1), n_blk=round(nblk, 1),
                                pass_per_blk=round(npass / nblk, 3) if nblk else None,
                                R_passages=round(Rp, 4), se_pass=round(sp_, 4),
                                R_blocks=round(Rb, 4), se_blk=round(sb_, 4),
                                delta=round(Rb - Rp, 4),
                                se_delta=round(math.sqrt(sp_ ** 2 + sb_ ** 2), 4))
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res, indent=1))


main()
