"""h309: own per-x narrow-passage data, written to h280/passlib.py's definitions.
Independent of h305/xl.py in its loop structure; validated against passlib's published figures."""
import math
import numpy as np


def xlevel(Y, Xf=1.0, Xhi=2.0, chunk=400_000):
    X = int(Xf * math.isqrt(Y))
    hi_x = int(Xhi * X)
    W = int(1.145 * (Y / float(hi_x) ** 3) ** (-1 / 3)) + 2
    us, ps, keys, xv_l = [], [], [], []
    lo = X + 1
    while lo <= hi_x:
        hi = min(hi_x, lo + chunk - 1)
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
        u = alpha - (1.0 - best)
        us.append(u)
        ps.append((u - np.floor(u)) - 0.5)
        j = np.rint(kmin * beta).astype(np.int64) % kmin
        n = np.rint(Y / x2.astype(np.float64) - j / kmin).astype(np.int64)
        keys.append(kmin * 10**12 + n * 10**6 + j)
        xv_l.append(xs.astype(np.float64))
        lo = hi + 1
    key = np.concatenate(keys); u = np.concatenate(us)
    psi = np.concatenate(ps); xv = np.concatenate(xv_l)
    uniq, inv = np.unique(key, return_inverse=True)
    cnt = np.bincount(inv, minlength=len(uniq)).astype(np.float64)
    B = np.bincount(inv, weights=psi, minlength=len(uniq))
    xc = np.bincount(inv, weights=xv, minlength=len(uniq)) / cnt
    kk = (uniq // 10**12).astype(np.int64)
    narrow_pass = kk > 0.44 * (Y / xc**3) ** (-1 / 6)
    return dict(Y=Y, X=X, W=W, u=u, psi=psi, xv=xv, inv=inv, kk=kk, cnt=cnt, B=B, xc=xc,
                npass=len(uniq), narrow_pass=narrow_pass, narrow_x=narrow_pass[inv],
                nN=int(narrow_pass[inv].sum()))
