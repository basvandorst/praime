#!/usr/bin/env python3
"""h224: independent implementation of the minimiser, the narrow set, runs and passages.

Written from the definition, with a different internal structure from h213/core.minim:
the k = 1..w0 candidates are built as a chunked 2-D array and reduced with argmin, instead of a
running np.where; the integer part n is taken as Y // x^2 directly rather than by rounding.

  b_x = min_{k>=1} ( k^2 gamma_x + || k beta'_x || ),   a_x = 1 - b_x,
  gamma_x = Y/x^3,  beta'_x = (Y mod x^2)/x^2,  alpha_x = (Y mod x)/x,
  narrow: k_x > 0.44 gamma_x^(-1/6).

Usage: mine.py Y nY seed out.npz [--verify]
"""
import sys, math
import numpy as np


def minim_mine(Y, xs, x2, w0=16, chunk=1 << 19):
    """returns (a, k) with the guaranteed stopping rule k <= sqrt(b/gamma)."""
    N = xs.size
    a = np.empty(N); kb = np.empty(N, dtype=np.int64)
    ks = np.arange(1, w0 + 1, dtype=np.int64)
    for s in range(0, N, chunk):
        e = min(s + chunk, N)
        xc = xs[s:e]; x2c = x2[s:e]
        g = Y / xc.astype(np.float64) ** 3
        r = Y % x2c
        # candidates: rows = k, cols = x
        t = ((ks[:, None] * r[None, :]) % x2c[None, :]) / x2c[None, :].astype(np.float64)
        cand = (ks[:, None] ** 2) * g[None, :] + np.minimum(t, 1.0 - t)
        iw = np.argmin(cand, axis=0)
        bb = cand[iw, np.arange(e - s)]
        kk = ks[iw]
        # extend where k^2 gamma could still win
        need = np.flatnonzero(bb > (w0 * w0) * g)
        k = w0 + 1
        while need.size:
            rr = r[need]; xx = x2c[need]; gg = g[need]
            tt = ((k * rr) % xx) / xx.astype(np.float64)
            val = (k * k) * gg + np.minimum(tt, 1.0 - tt)
            up = val < bb[need]
            bb[need[up]] = val[up]; kk[need[up]] = k
            need = need[bb[need] > (k * k) * gg]
            k += 1
            if k > 10 ** 6:
                break
        a[s:e] = 1.0 - bb; kb[s:e] = kk
    return a, kb


def one(Y, xs, x2):
    a, k = minim_mine(Y, xs, x2)
    g = Y / xs.astype(np.float64) ** 3
    alpha = (Y % xs) / xs.astype(np.float64)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    ind = alpha >= a
    nar = k > 0.44 * g ** (-1 / 6)
    if not nar.any():
        return None
    xn = xs[nar]; psin = psi[nar]; kn = k[nar]
    x2n = x2[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n                                   # integer part, taken directly
    gap = np.diff(xn) != 1
    newr = np.concatenate(([True], gap))
    newp = np.concatenate(([True], gap | (np.diff(kn) != 0) | (np.diff(nn) != 0) | (np.diff(jn) != 0)))
    sr = np.flatnonzero(newr); sp = np.flatnonzero(newp)
    Br = np.add.reduceat(psin, sr)
    Bp = np.add.reduceat(psin, sp)
    ends = np.append(sr[1:], xn.size)
    ell = (ends - sr).astype(np.float64)
    ridx = np.searchsorted(sr, sp, side='right') - 1
    npass = np.bincount(ridx, minlength=sr.size).astype(np.float64)
    Q_in = np.bincount(ridx, weights=Bp * Bp, minlength=sr.size)
    km = np.bincount(ridx, weights=np.diff(np.append(sp, xn.size)) * kn[sp],
                     minlength=sr.size) / np.maximum(ell, 1e-30)
    return dict(V=float(ind.sum()), Cnar=float(psin.sum()), Ar=float(np.abs(Br).sum()),
                Ap=float(np.abs(Bp).sum()), NN=float(xn.size)), \
        dict(Br=Br, ell=ell, npass=npass, Q_in=Q_in, kmean=km, x0=xn[sr].astype(np.float64))


def verify(Y):
    sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
    import core
    X = int(math.isqrt(Y) // 2)
    xs, x2 = core.block(X)
    a1, k1, g, al, _, _ = core.minim(Y, xs, x2)
    a2, k2 = minim_mine(Y, xs, x2)
    n1 = k1 > 0.44 * g ** (-1 / 6)
    n2 = k2 > 0.44 * g ** (-1 / 6)
    print(f"verify Y={Y:.3g} X={X}: max|da|={np.abs(a1-a2).max():.2e}  k diffs={int((k1!=k2).sum())}  "
          f"narrow diffs={int((n1!=n2).sum())}  ind diffs="
          f"{int(((al>=a1)!=(al>=a2)).sum())}  narrow={int(n2.sum())}")
    return np.abs(a1 - a2).max(), int((n1 != n2).sum())


def main():
    if sys.argv[1] == '--verify':
        for Y in (10 ** 8, 10 ** 10):
            verify(Y)
        return
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    X = int(math.isqrt(Yc) // 2)
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    x2 = xs * xs
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    G, PER, owner = [], [], []
    for Y in Ys:
        r = one(int(Y), xs, x2)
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
    print(f"Y={Yc:.3g} X={X} nY={len(G)} K0={K0:.3f} Ar/mu={(res['Ar']/res['V']).mean():.5f} "
          f"Ap/mu={(res['Ap']/res['V']).mean():.5f} NR={np.mean([p['Br'].size for p in PER]):.2f}")


main()
