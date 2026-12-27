#!/usr/bin/env python3
"""h236: the (n,k) box of the narrow passages, and the phase derivatives on it.

Usage: box.py Y nY seed out.json [--impl mine]
Per sampled Y: distinct n, distinct k, j-class structure, and per-passage |F'|, |F''|, |det Hess|
for F = 2 u sqrt(n + j/k), u = sqrt(Y).
"""
import sys, math, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h224')
import core


def passages(Y, xs, x2, impl='core'):
    if impl == 'mine':
        import mine
        a, k = mine.minim_mine(Y, xs, x2)
        xf = xs.astype(np.float64); g = Y / xf ** 3.0; alpha = (Y % xs) / xf
    else:
        a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    nar = k > 0.44 * g ** (-1 / 6)
    if not nar.any():
        return None
    xn = xs[nar]; kn = k[nar]; x2n = x2[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    newp = np.concatenate(([True], gap | (np.diff(kn) != 0) | (np.diff(nn) != 0) | (np.diff(jn) != 0)))
    sp_ = np.flatnonzero(newp)
    return kn[sp_], nn[sp_], jn[sp_], np.diff(np.append(sp_, xn.size)).astype(np.float64)


def one(Y, xs, x2, impl='core'):
    r = passages(Y, xs, x2, impl)
    if r is None:
        return None
    kp, np_, jp, lp = r
    u = math.sqrt(Y)
    kf = kp.astype(np.float64); jf = jp.astype(np.float64); nf = np_.astype(np.float64)
    L = nf + jf / kf
    Fp = u * jf / (kf ** 2 * np.sqrt(L))                       # |F_k|
    Fpp = np.abs(2 * u * jf / (kf ** 3 * np.sqrt(L)) - u * jf ** 2 / (2 * kf ** 4 * L ** 1.5))
    det = u * u * jf / (kf ** 3 * L ** 2)                      # |det Hess| in (n,k)
    P = kp.size
    # j-class structure (j = 0 excluded from "classes": j=0 means L integral, det = 0)
    cj = np.bincount(jp)
    jmax = int(cj.max()); jmode = int(cj.argmax())
    inmode = jp == jmode
    nk_pairs = len(set(zip(kp[inmode].tolist(), np_[inmode].tolist())))
    nz = cj[cj > 0]
    return dict(Y=float(Y), P=int(P),
                dn=int(np.unique(np_).size), dk=int(np.unique(kp).size),
                dj=int(nz.size), kmax=int(kp.max()), kmin=int(kp.min()),
                jzero=float((jp == 0).mean()),
                jmax_share=float(jmax / P), jclass_med=float(np.median(nz)),
                jmode=jmode, nk_in_mode=int(nk_pairs),
                Fp_med=float(np.median(Fp)), Fp_ge=float((Fp >= Y ** (1 / 6)).mean()),
                Fpp_med=float(np.median(Fpp)), Fpp_ge1=float((Fpp >= 1).mean()),
                Fpp_over_j=float(np.median(Fpp / np.maximum(jf, 1))),
                det_med=float(np.median(det)), det_over_sq=float(np.median(det) / math.sqrt(Y)),
                ell_med=float(np.median(lp)))


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    impl = 'mine' if '--impl' in sys.argv and sys.argv[sys.argv.index('--impl') + 1] == 'mine' else 'core'
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    rows = []
    for Y in Ys.tolist():
        r = one(Y, xs, x2, impl)
        if r is not None:
            rows.append(r)
    json.dump(dict(Yc=Yc, impl=impl, seed=seed, X=X, rows=rows), open(out, 'w'))
    print(f"Y~{Yc:.1e} impl={impl} nY={len(rows)} X={X}")
    for key in ('P', 'dn', 'dk', 'jmax_share', 'jclass_med', 'nk_in_mode',
                'Fpp_med', 'Fpp_ge1', 'Fpp_over_j', 'Fp_ge', 'det_over_sq', 'jzero'):
        v = np.array([r[key] for r in rows], dtype=float)
        print(f"  {key:12s} median={np.median(v):10.4f}  mean={v.mean():10.4f}  "
              f"se={v.std(ddof=1)/math.sqrt(v.size):8.4f}  max={v.max():10.4f}")


main()
