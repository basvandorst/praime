"""h280: narrow-passage decomposition of a top-of-band block.
Method follows gap/h180/narrow.py (exact alpha, beta from integer remainders; minimiser k;
j = round(k beta) mod k; n = round(Y/x^2 - j/k); B = sum of psi(Y/x - a) over the passage),
but the minimiser is a k-loop, not an outer product, so Y = 1e12 fits in memory."""
import math
import numpy as np


def block_passages(Y, Xf=1.0, chunk=400_000):
    """Block x in (X, 2X], X = Xf*sqrt(Y). Returns dict of per-passage arrays."""
    X = int(Xf * math.isqrt(Y))
    gmin = Y / (2.0 * X) ** 3
    W = int(1.145 * gmin ** (-1 / 3)) + 2
    kk_l, nn_l, jj_l, B_l, cnt_l, xc_l = [], [], [], [], [], []
    keys_l = []
    lo = X + 1
    while lo <= 2 * X:
        hi = min(2 * X, lo + chunk - 1)
        xs = np.arange(lo, hi + 1, dtype=np.int64)
        x2 = xs * xs
        alpha = (Y % xs) / xs
        beta = (Y % x2) / x2
        gamma = Y / xs.astype(np.float64) ** 3
        best = np.full(xs.shape, np.inf)
        kmin = np.ones(xs.shape, dtype=np.int64)
        for k in range(1, W + 1):
            t = np.mod(k * beta, 1.0)
            v = (k * k) * gamma + np.minimum(t, 1.0 - t)
            upd = v < best
            best[upd] = v[upd]
            kmin[upd] = k
        a = 1.0 - best
        u = alpha - a
        psi = (u - np.floor(u)) - 0.5
        k = kmin
        j = np.rint(k * beta).astype(np.int64) % k
        n = np.rint(Y / x2.astype(np.float64) - j / k).astype(np.int64)
        keys_l.append(k * 10**12 + n * 10**6 + j)
        kk_l.append(psi); cnt_l.append(xs.astype(np.float64))
        lo = hi + 1
    key = np.concatenate(keys_l); psi = np.concatenate(kk_l); xsall = np.concatenate(cnt_l)
    uniq, inv = np.unique(key, return_inverse=True)
    npass = len(uniq)
    B = np.bincount(inv, weights=psi, minlength=npass)
    cnt = np.bincount(inv, minlength=npass).astype(np.float64)
    xc = np.bincount(inv, weights=xsall, minlength=npass) / cnt
    kk = (uniq // 10**12).astype(np.int64)
    nn = ((uniq // 10**6) % 10**6).astype(np.int64)
    jj = (uniq % 10**6).astype(np.int64)
    gpass = Y / xc**3
    narrow = kk > 0.44 * gpass ** (-1 / 6)
    return dict(Y=Y, X=X, W=W, k=kk, n=nn, j=jj, B=B, cnt=cnt, xc=xc,
                narrow=narrow, npass=npass, mu=0.48 * Y ** (1 / 3))


def per_k(d):
    """Xi_k = sum of B over narrow passages with that k; also sum|B| per k."""
    kk = d['k'][d['narrow']]; BB = d['B'][d['narrow']]
    ks = np.unique(kk)
    xi = np.array([BB[kk == k].sum() for k in ks])
    ab = np.array([np.abs(BB[kk == k]).sum() for k in ks])
    npk = np.array([int((kk == k).sum()) for k in ks])
    return ks, xi, ab, npk


def cf_maxpq(v, terms=8):
    """largest partial quotient of the continued fraction of v, first `terms` terms."""
    m = 0
    for _ in range(terms):
        a = math.floor(v)
        m = max(m, a)
        r = v - a
        if r < 1e-12:
            break
        v = 1.0 / r
    return m
