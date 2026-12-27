"""h310: own per-x narrow-passage machinery, written to passlib's definitions
(gap/h280/passlib.py), returning the per-x sawtooth arguments u_x on the narrow set
so that T_m = sum_{x in N} e(m u_x) can be formed directly.  No weight w enters."""
import math
import numpy as np


def narrow_u(Y, Xf=1.0, chunk=500_000):
    """Return dict with u (float64, the narrow-set sawtooth arguments), plus the
    aggregate figures passlib publishes, for validation."""
    X = int(Xf * math.isqrt(Y))
    gmin = Y / (2.0 * X) ** 3
    W = int(1.145 * gmin ** (-1 / 3)) + 2
    key_l, u_l, psi_l, x_l = [], [], [], []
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
        u_l.append(u); psi_l.append(psi); x_l.append(xs.astype(np.float64))
        lo = hi + 1
    key = np.concatenate(key_l); u = np.concatenate(u_l)
    psi = np.concatenate(psi_l); xsall = np.concatenate(x_l)
    uniq, inv = np.unique(key, return_inverse=True)
    npass = len(uniq)
    B = np.bincount(inv, weights=psi, minlength=npass)
    cnt = np.bincount(inv, minlength=npass).astype(np.float64)
    xc = np.bincount(inv, weights=xsall, minlength=npass) / cnt
    kk = (uniq // 10**12).astype(np.int64)
    gpass = Y / xc**3
    narrow = kk > 0.44 * gpass ** (-1 / 6)
    sel = narrow[inv]                      # per-x membership of a narrow passage
    return dict(Y=Y, X=X, W=W, npass=npass, nnarrow=int(narrow.sum()),
                net=float(B[narrow].sum()), sabs=float(np.abs(B[narrow]).sum()),
                rms=float(np.sqrt((B[narrow] ** 2).mean())),
                u=u[sel], k_of_x=kk[inv][sel], pid=inv[sel], B=B, narrow=narrow,
                allsabs=float(np.abs(B).sum()))
