"""h302: x-level narrow-passage harmonics. Own implementation, same definitions as h280/passlib.py.
Returns per-x sawtooth argument u and the narrow mask, so T_m = sum_{x narrow} e(m u_x)."""
import math
import numpy as np


def xlevel(Y, Xf=1.0, Xhi=2.0, chunk=400_000):
    """Block x in (X, Xhi*X], X = Xf*isqrt(Y). Per-x u, psi, passage ids, narrow mask."""
    X = int(Xf * math.isqrt(Y))
    hi_x = int(Xhi * X)
    gmin = Y / float(hi_x) ** 3
    W = int(1.145 * gmin ** (-1 / 3)) + 2
    us, ps, keys, xs_all = [], [], [], []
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
        a = 1.0 - best
        u = alpha - a
        psi = (u - np.floor(u)) - 0.5
        k = kmin
        j = np.rint(k * beta).astype(np.int64) % k
        n = np.rint(Y / x2.astype(np.float64) - j / k).astype(np.int64)
        keys.append(k * 10**12 + n * 10**6 + j)
        us.append(u); ps.append(psi); xs_all.append(xs.astype(np.float64))
        lo = hi + 1
    key = np.concatenate(keys); u = np.concatenate(us)
    psi = np.concatenate(ps); xv = np.concatenate(xs_all)
    uniq, inv = np.unique(key, return_inverse=True)
    npass = len(uniq)
    B = np.bincount(inv, weights=psi, minlength=npass)
    cnt = np.bincount(inv, minlength=npass).astype(np.float64)
    xc = np.bincount(inv, weights=xv, minlength=npass) / cnt
    kk = (uniq // 10**12).astype(np.int64)
    gpass = Y / xc**3
    narrow_pass = kk > 0.44 * gpass ** (-1 / 6)
    narrow_x = narrow_pass[inv]              # broadcast the per-passage cut back to x
    return dict(Y=Y, X=X, W=W, u=u, psi=psi, inv=inv, npass=npass,
                k=kk, B=B, cnt=cnt, xc=xc, narrow_pass=narrow_pass,
                narrow_x=narrow_x, nN=int(narrow_x.sum()))


def T(d, m):
    """|T_m| = |sum_{x narrow} e(m u_x)|, exactly the m-th harmonic of the narrow-passage sum."""
    uu = d['u'][d['narrow_x']]
    ph = 2.0 * np.pi * m * uu
    return float(abs(complex(np.cos(ph).sum(), np.sin(ph).sum())))
