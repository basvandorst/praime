"""h308: independent x-level narrow-passage harmonics.
Definitions follow gap/h280/passlib.py, but this returns per-x data and computes
T_m = sum_{x in N} e(m u_x) directly (numpy complex exponentials), and also K's
literal left side L_m = sum_passages e(2 m sqrt(Y L)) * w_{m,k}(j).
No reuse of h302 code.  Exact integer remainders for alpha, beta.
"""
import math
import numpy as np


def xlevel(Y, Xf=1.0):
    """Per-x arrays for the block x in (X, 2X], X = Xf*isqrt(Y)."""
    X = int(Xf * math.isqrt(Y))
    gmin = Y / (2.0 * X) ** 3
    W = int(1.145 * gmin ** (-1 / 3)) + 2
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    x2 = xs * xs
    alpha = (Y % xs) / xs                      # exact integer remainder
    beta = (Y % x2) / x2                       # exact integer remainder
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
    key = k * 10**12 + n * 10**6 + j
    return dict(Y=Y, X=X, W=W, xs=xs, u=u, psi=psi, k=k, n=n, j=j, key=key)


def narrow_mask(d):
    """Narrow test applied per passage on the passage's mean x, as passlib does."""
    uniq, inv = np.unique(d['key'], return_inverse=True)
    npass = len(uniq)
    cnt = np.bincount(inv, minlength=npass).astype(np.float64)
    xc = np.bincount(inv, weights=d['xs'].astype(np.float64), minlength=npass) / cnt
    kk = (uniq // 10**12).astype(np.int64)
    gpass = d['Y'] / xc**3
    nar = kk > 0.44 * gpass ** (-1 / 6)
    return uniq, inv, nar, cnt, xc, npass


def harmonics(u, ms):
    """T_m for each m in ms, by direct exponentials with phase reduced mod 1."""
    out = np.empty(len(ms), dtype=np.complex128)
    for i, m in enumerate(ms):
        ph = np.mod(m * u, 1.0)
        out[i] = np.exp(2j * np.pi * ph).sum()
    return out


def literal_K(d, inv, nar, uniq, ms):
    """L_m = sum_passages e(2 m sqrt(Y L)) * w_{m,k}(j), w = sum_{x in I} e(-m j x/k)."""
    Y = d['Y']
    keep = nar[inv]                      # x's in narrow passages
    pid = inv[keep]
    xs = d['xs'][keep].astype(np.float64)
    kk = (uniq // 10**12).astype(np.int64)
    nn = ((uniq // 10**6) % 10**6).astype(np.int64)
    jj = (uniq % 10**6).astype(np.int64)
    # remap passage ids to 0..P-1 over narrow passages only
    npid = np.unique(pid)
    remap = -np.ones(len(uniq), dtype=np.int64)
    remap[npid] = np.arange(len(npid))
    pidx = remap[pid]
    kx = kk[pid].astype(np.float64)
    jx = jj[pid].astype(np.float64)
    Lp = nn[npid].astype(np.float64) + jj[npid].astype(np.float64) / kk[npid]
    c0 = 2.0 * np.sqrt(Y * Lp)
    out = np.empty(len(ms), dtype=np.complex128)
    for i, m in enumerate(ms):
        ph = np.mod(-m * jx * xs / kx, 1.0)
        z = np.exp(2j * np.pi * ph)
        w = np.zeros(len(npid), dtype=np.complex128)
        np.add.at(w, pidx, z)
        out[i] = (np.exp(2j * np.pi * np.mod(m * c0, 1.0)) * w).sum()
    return out


def passage_ratio(d, inv, nar, uniq, ms):
    """R(m) = sum_pass |sum_{x in I} e(m u_x)| / sum_pass |w_{m,k}(j)| over narrow passages."""
    Y = d['Y']
    keep = nar[inv]
    pid = inv[keep]
    xs = d['xs'][keep].astype(np.float64)
    uu = d['u'][keep]
    kk = (uniq // 10**12).astype(np.int64)
    jj = (uniq % 10**6).astype(np.int64)
    npid = np.unique(pid)
    remap = -np.ones(len(uniq), dtype=np.int64)
    remap[npid] = np.arange(len(npid))
    pidx = remap[pid]
    kx = kk[pid].astype(np.float64)
    jx = jj[pid].astype(np.float64)
    P = len(npid)
    num = np.empty(len(ms)); den = np.empty(len(ms))
    for i, m in enumerate(ms):
        zt = np.exp(2j * np.pi * np.mod(m * uu, 1.0))
        tt = np.zeros(P, dtype=np.complex128); np.add.at(tt, pidx, zt)
        zw = np.exp(2j * np.pi * np.mod(-m * jx * xs / kx, 1.0))
        ww = np.zeros(P, dtype=np.complex128); np.add.at(ww, pidx, zw)
        num[i] = np.abs(tt).sum(); den[i] = np.abs(ww).sum()
    return num, den
