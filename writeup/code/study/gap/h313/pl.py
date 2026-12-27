"""h313: own per-x narrow-passage implementation, written to passlib.py's definitions.
Returns the per-x u values (mod 1) of the narrow set N, plus per-passage structure.
Independent of gap/h280/passlib.py: no import, same definitions."""
import math
import numpy as np


def block(Y, Xf=1.0, chunk=400_000):
    X = int(Xf * math.isqrt(Y))
    gmin = Y / (2.0 * X) ** 3
    W = int(1.145 * gmin ** (-1 / 3)) + 2
    key_l, psi_l, xs_l = [], [], []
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
        key_l.append(k * 10**12 + n * 10**6 + j)
        psi_l.append(psi)
        xs_l.append(xs)
        lo = hi + 1
    key = np.concatenate(key_l); psi = np.concatenate(psi_l); xs = np.concatenate(xs_l)
    uniq, inv = np.unique(key, return_inverse=True)
    npass = len(uniq)
    B = np.bincount(inv, weights=psi, minlength=npass)
    cnt = np.bincount(inv, minlength=npass).astype(np.float64)
    xc = np.bincount(inv, weights=xs.astype(np.float64), minlength=npass) / cnt
    kk = (uniq // 10**12).astype(np.int64)
    nn = ((uniq // 10**6) % 10**6).astype(np.int64)
    jj = (uniq % 10**6).astype(np.int64)
    gpass = Y / xc**3
    narrow = kk > 0.44 * gpass ** (-1 / 6)
    return dict(Y=Y, X=X, W=W, k=kk, n=nn, j=jj, B=B, cnt=cnt, xc=xc, narrow=narrow,
                npass=npass, psi=psi, xs=xs, inv=inv)


def narrow_u(d):
    """u mod 1 for x in N, with passage id; u = psi + 1/2 (frac part)."""
    sel = d['narrow'][d['inv']]
    return (d['psi'][sel] + 0.5), d['inv'][sel], d['xs'][sel]
