#!/usr/bin/env python3
"""h213: the repaired measurement base.

Exact minimiser with a guaranteed stopping rule (h210's safe.py criterion k <= sqrt(b/gamma)),
integer-exact fractional parts, and the minimiser index k returned so that the narrow set can be
formed.  Also the capped minimiser of h205's window.py, for the defect comparison.

b_x = min_{k>=1} (k^2 gamma_x + ||k beta'_x||),  a_x = 1 - b_x,
alpha_x = (Y mod x)/x,  beta'_x = (Y mod x^2)/x^2,  gamma_x = Y/x^3.
"""
import numpy as np


def block(X):
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    return xs, xs * xs


def minim(Y, xs, x2, w0=16, wcap=10 ** 6):
    """Exact (a, k) with the guaranteed range.  Integer-exact fractional parts."""
    xf = xs.astype(np.float64)
    g = Y / xf ** 3.0
    r = Y % x2                                    # beta' = r / x2, exact
    alpha = (Y % xs) / xf                         # exact
    best = np.full(xs.shape, np.inf)
    kb = np.zeros(xs.shape, dtype=np.int64)
    for k in range(1, w0 + 1):
        t = ((k * r) % x2) / x2.astype(np.float64)
        val = (k * k) * g + np.minimum(t, 1.0 - t)
        upd = val < best
        best = np.where(upd, val, best)
        kb = np.where(upd, k, kb)
    need = best > (w0 * w0) * g                   # k^2 gamma >= best cannot win
    nrep = int(need.sum())
    wmax = w0
    if nrep:
        idx = np.nonzero(need)[0]
        gb, bb, rb, x2b, kbb = g[idx], best[idx], r[idx], x2[idx], kb[idx]
        k = w0 + 1
        while idx.size and k <= wcap:
            t = ((k * rb) % x2b) / x2b.astype(np.float64)
            val = (k * k) * gb + np.minimum(t, 1.0 - t)
            upd = val < bb
            bb = np.where(upd, val, bb)
            kbb = np.where(upd, k, kbb)
            alive = bb > (k * k) * gb
            if not alive.all():
                best[idx[~alive]] = bb[~alive]
                kb[idx[~alive]] = kbb[~alive]
                idx, gb, bb, rb, x2b, kbb = (idx[alive], gb[alive], bb[alive],
                                             rb[alive], x2b[alive], kbb[alive])
            wmax = k
            k += 1
        if idx.size:
            best[idx] = bb
            kb[idx] = kbb
    a = 1.0 - best
    return a, kb, g, alpha, nrep, wmax


def minim_capped(Y, xs, x2, X):
    """h205/h209's minimiser: k <= W = int(1.145 gamma^(-1/3)) + 3, floating beta'."""
    xf = xs.astype(np.float64)
    g = Y / xf ** 3.0
    W = int(1.145 * (Y / (X + 1) ** 3) ** (-1 / 3)) + 3
    ks = np.arange(1, W + 1, dtype=np.float64)
    beta = (Y % x2) / x2.astype(np.float64)
    alpha = (Y % xs) / xf
    kbm = np.outer(beta, ks)
    val = np.outer(g, ks * ks) + np.abs(kbm - np.rint(kbm))
    kmin = np.argmin(val, axis=1)
    mn = val[np.arange(len(xs)), kmin]
    return 1.0 - mn, (kmin + 1).astype(np.int64), g, alpha, W


def stats(Y, xs, x2, capped_X=None):
    """All quantities sections 247-252 quote, at one Y."""
    if capped_X is None:
        a, k, g, alpha, nrep, wmax = minim(Y, xs, x2)
    else:
        a, k, g, alpha, wmax = minim_capped(Y, xs, x2, capped_X)
        nrep = 0
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    ind = alpha >= a
    nar = k > 0.44 * g ** (-1 / 6)
    out = dict(V=float(ind.sum()), C=float(psi.sum()), S=float(psi[nar].sum()),
               nrep=nrep, wmax=wmax)
    # passages: maximal runs of consecutive narrow x with equal (k, n, j)
    kn = k[nar]
    if kn.size == 0:
        out.update(P=0.0, l1B=0.0, Cnar=0.0)
        return out, a, k, alpha, ind
    rn = (Y % x2[nar])
    jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    xn = xs[nar]
    psin = psi[nar]
    newrun = np.ones(xn.size, dtype=bool)
    newrun[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1])
                  | (np.diff(xn) != 1))
    start = np.flatnonzero(newrun)
    B = np.add.reduceat(psin, start)
    out.update(P=float(start.size), l1B=float(np.abs(B).sum()), Cnar=float(B.sum()))
    return out, a, k, alpha, ind
