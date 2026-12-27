"""Runs of constant (k,n,j) in x, with per-x psi retained so runs can be trimmed.
Same minimiser and same definitions as gap/h280/passlib.py (verified: 8 of 8 h180 figures)."""
import math, numpy as np


def block(Y, Xf=1.0):
    X = int(Xf * math.isqrt(Y))
    gmin = Y / (2.0 * X) ** 3
    W = int(1.145 * gmin ** (-1 / 3)) + 2
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    x2 = xs * xs
    alpha = (Y % xs) / xs
    beta = (Y % x2) / x2
    gamma = Y / xs.astype(np.float64) ** 3
    best = np.full(xs.shape, np.inf)
    kmin = np.ones(xs.shape, dtype=np.int64)
    for k in range(1, W + 1):
        t = np.mod(k * beta, 1.0)
        v = (k * k) * gamma + np.minimum(t, 1.0 - t)
        u = v < best
        best[u] = v[u]; kmin[u] = k
    u = alpha - (1.0 - best)
    psi = (u - np.floor(u)) - 0.5
    k = kmin
    j = np.rint(k * beta).astype(np.int64) % k
    n = np.rint(Y / x2.astype(np.float64) - j / k).astype(np.int64)
    key = k * 10 ** 12 + n * 10 ** 6 + j
    chg = np.r_[True, key[1:] != key[:-1]]
    rid = np.cumsum(chg) - 1
    nr = int(rid[-1]) + 1
    st = np.where(chg)[0]
    en = np.r_[st[1:] - 1, len(xs) - 1]
    L = en - st + 1
    B = np.bincount(rid, weights=psi, minlength=nr)
    kr, nn, jj = k[st], n[st], j[st]
    xc = 0.5 * (xs[st] + xs[en])
    gp = Y / xc ** 3
    narrow = kr > 0.44 * gp ** (-1 / 6)
    return dict(Y=Y, X=X, W=W, xs=xs, psi=psi, beta=beta, gamma=gamma, rid=rid,
                st=st, en=en, L=L, B=B, k=kr, n=nn, j=jj, xc=xc, narrow=narrow, nr=nr)


def trimmed_B(d, g):
    """B with g values of x removed from each end of every run (runs with L<=2g give 0)."""
    if g == 0:
        return d['B'].copy(), d['L'].copy()
    cs = np.r_[0.0, np.cumsum(d['psi'])]
    lo = np.minimum(d['st'] + g, d['en'] + 1)
    hi = np.maximum(d['en'] - g + 1, lo)
    return cs[hi] - cs[lo], hi - lo


def spearman_lag(v, h):
    """Spearman rank autocorrelation at lag h over consecutive entries of v."""
    n = len(v)
    if n <= h + 2:
        return float('nan'), 0
    r = np.empty(n); r[np.argsort(v, kind='stable')] = np.arange(n)
    a, b = r[:-h], r[h:]
    a = a - a.mean(); b = b - b.mean()
    den = math.sqrt((a * a).sum() * (b * b).sum())
    return (float((a * b).sum() / den) if den > 0 else float('nan')), n - h
