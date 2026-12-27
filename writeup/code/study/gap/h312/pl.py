"""h312: per-x narrow-passage data, written to passlib.py's definitions.
Returns per-x arrays (x, u mod 1, psi, passage index) plus per-passage k,n,j,narrow."""
import math
import numpy as np


def perx(Y, Xf=1.0, Xf_hi=2.0, chunk=400_000):
    """x in (Xf*sqrt(Y), Xf_hi*sqrt(Y)].  Mirrors gap/h280/passlib.py exactly."""
    X = int(Xf * math.isqrt(Y))
    Xhi = int(Xf_hi * math.isqrt(Y))
    gmin = Y / float(Xhi) ** 3
    W = int(1.145 * gmin ** (-1 / 3)) + 2
    xs_l, u_l, psi_l, key_l = [], [], [], []
    lo = X + 1
    while lo <= Xhi:
        hi = min(Xhi, lo + chunk - 1)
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
        xs_l.append(xs); u_l.append(u - np.floor(u)); psi_l.append(psi)
        lo = hi + 1
    x = np.concatenate(xs_l); u = np.concatenate(u_l); psi = np.concatenate(psi_l)
    key = np.concatenate(key_l)
    uniq, inv = np.unique(key, return_inverse=True)
    npass = len(uniq)
    B = np.bincount(inv, weights=psi, minlength=npass)
    cnt = np.bincount(inv, minlength=npass).astype(np.float64)
    xc = np.bincount(inv, weights=x.astype(np.float64), minlength=npass) / cnt
    kk = (uniq // 10**12).astype(np.int64)
    nn = ((uniq // 10**6) % 10**6).astype(np.int64)
    jj = (uniq % 10**6).astype(np.int64)
    gpass = Y / xc**3
    narrow = kk > 0.44 * gpass ** (-1 / 6)
    return dict(Y=Y, X=X, Xhi=Xhi, W=W, x=x, u=u, psi=psi, pid=inv,
                k=kk, n=nn, j=jj, B=B, cnt=cnt, xc=xc, narrow=narrow, npass=npass)


def narrow_set(d):
    """x and u restricted to narrow passages, plus each point's passage id and k."""
    m = d['narrow'][d['pid']]
    return d['x'][m], d['u'][m], d['pid'][m], d['k'][d['pid'][m]]
