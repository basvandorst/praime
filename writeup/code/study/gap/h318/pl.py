"""h318: per-x narrow-passage data, written to gap/h280/passlib.py's definitions.
Independent of h312/h314's copies; verified against passlib's published figures in mach.py."""
import math
import numpy as np


def perx(Y, Xf=1.0, Xf_hi=2.0, chunk=400_000):
    """x in (Xf*isqrt(Y), Xf_hi*isqrt(Y)]; mirrors passlib.block_passages point for point."""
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
    gpass = Y / xc**3
    narrow = kk > 0.44 * gpass ** (-1 / 6)
    return dict(Y=Y, X=X, Xhi=Xhi, W=W, x=x, u=u, psi=psi, pid=inv,
                k=kk, B=B, cnt=cnt, xc=xc, narrow=narrow, npass=npass)


def narrow_set(d):
    m = d['narrow'][d['pid']]
    return d['x'][m], d['u'][m]


TINY = 1e-13


def DM(t, M):
    """sum_{m=1}^{M} cos(2 pi m t), exact closed form, vectorised."""
    s = np.sin(np.pi * t)
    small = np.abs(s) < TINY
    return np.where(small, float(M),
                    np.sin((2 * M + 1) * np.pi * t) / (2 * np.where(small, 1.0, s)) - 0.5)


def cd_profile(x, u, M, dmax):
    """c_d for d = 1..dmax, normalised so that sum_d c_d = OD, plus pair counts."""
    N = len(x)
    lo, hi = int(x.min()), int(x.max())
    pos = np.full(hi - lo + 1, -1, dtype=np.int64)
    pos[x - lo] = np.arange(N)
    c = np.zeros(dmax + 1)
    npair = np.zeros(dmax + 1, dtype=np.int64)
    for d in range(1, dmax + 1):
        xp = x + d
        ok = xp <= hi
        idx = np.full(N, -1, dtype=np.int64)
        idx[ok] = pos[xp[ok] - lo]
        sel = idx >= 0
        if not sel.any():
            continue
        t = u[idx[sel]] - u[sel]
        c[d] = 2.0 * DM(t, M).sum() / (M * N)
        npair[d] = int(sel.sum())
    return c, npair
