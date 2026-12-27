"""h316: own per-x narrow-passage implementation + AP models for K'''.
Definitions copied from gap/h280/passlib.py (not imported at runtime); validated
against passlib's per-passage arrays element-by-element in valid.py."""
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
        u = alpha - (1.0 - best)
        psi_l.append((u - np.floor(u)) - 0.5)
        j = np.rint(kmin * beta).astype(np.int64) % kmin
        n = np.rint(Y / x2.astype(np.float64) - j / kmin).astype(np.int64)
        key_l.append(kmin * 10**12 + n * 10**6 + j)
        xs_l.append(xs)
        lo = hi + 1
    key = np.concatenate(key_l); psi = np.concatenate(psi_l); xs = np.concatenate(xs_l)
    uniq, inv = np.unique(key, return_inverse=True)
    np_ = len(uniq)
    cnt = np.bincount(inv, minlength=np_).astype(np.float64)
    B = np.bincount(inv, weights=psi, minlength=np_)
    xc = np.bincount(inv, weights=xs.astype(np.float64), minlength=np_) / cnt
    kk = (uniq // 10**12).astype(np.int64)
    nn = ((uniq // 10**6) % 10**6).astype(np.int64)
    jj = (uniq % 10**6).astype(np.int64)
    narrow = kk > 0.44 * (Y / xc**3) ** (-1 / 6)
    return dict(Y=Y, X=X, W=W, k=kk, n=nn, j=jj, B=B, cnt=cnt, xc=xc,
                narrow=narrow, npass=np_, psi=psi, xs=xs, inv=inv)


def narrow_u(d):
    sel = d['narrow'][d['inv']]
    return (d['psi'][sel] + 0.5), d['inv'][sel], d['xs'][sel]


def runs_of(pid, xs):
    """maximal x-intervals inside one passage"""
    brk = np.nonzero((np.diff(xs) != 1) | (np.diff(pid) != 0))[0] + 1
    st = np.concatenate(([0], brk))
    en = np.concatenate((brk, [len(xs)]))
    return st, en - st


def prep(Y, Xf=1.0):
    d = block(Y, Xf)
    u, pid, xs = narrow_u(d)
    st, L = runs_of(pid, xs)
    k = d['k'][pid[st]].astype(np.float64)
    j = d['j'][pid[st]].astype(np.float64)
    xm = xs[st] + (L // 2)
    beta = np.array([(Y % (int(x) * int(x))) / float(int(x) * int(x)) for x in xm])
    return dict(Y=Y, u=u, N=len(u), A=u[st], L=L.astype(np.float64),
                th_jk=-j / k, th_b=-beta, k=k, j=j, beta=beta,
                xm=xm, nruns=len(L), d=d)


def harm_T(P, ms, chunk=64):
    """|T_m|^2 for m in ms (array), exact phases from u."""
    u = P['u']; out = np.empty(len(ms))
    for i in range(0, len(ms), chunk):
        mm = ms[i:i + chunk]
        ph = np.exp(2j * np.pi * np.outer(mm, u))
        out[i:i + chunk] = np.abs(ph.sum(axis=1)) ** 2
    return out


def harm_G(P, ms, th, chunk=64):
    """|G_m|^2 for the AP model with step th (per run), including the
    geometric sum's phase e(m*th*(L-1)/2)."""
    L = P['L']; A = P['A']; out = np.empty(len(ms))
    for i in range(0, len(ms), chunk):
        mm = ms[i:i + chunk]
        ph = np.outer(mm, th)                      # m*theta
        den = np.sin(np.pi * ph)
        small = np.abs(den) < 1e-12
        num = np.sin(np.pi * ph * L[None, :])
        geo = np.where(small, np.broadcast_to(L, ph.shape), num / np.where(small, 1.0, den))
        G = (np.exp(2j * np.pi * (ph * (L[None, :] - 1) / 2.0 + np.outer(mm, A))) * geo).sum(axis=1)
        out[i:i + chunk] = np.abs(G) ** 2
    return out


def harm_G_full(P, ms, th, chunk=16):
    """|G_m|^2 by direct per-x summation of the AP model (no closed form) --
    independent route, used as a cross-check of harm_G."""
    L = P['L'].astype(np.int64); A = P['A']
    idx = np.concatenate([np.arange(l) for l in L])
    rep = np.repeat(np.arange(len(L)), L)
    v = A[rep] + idx * th[rep]
    out = np.empty(len(ms))
    for i in range(0, len(ms), chunk):
        mm = ms[i:i + chunk]
        out[i:i + chunk] = np.abs(np.exp(2j * np.pi * np.outer(mm, v)).sum(axis=1)) ** 2
    return out


def harm_E(P, ms, th, chunk=16):
    """|T_m - G_m|^2 -- needs the complex values, so recomputed here."""
    u = P['u']; L = P['L']; A = P['A']
    out = np.empty(len(ms))
    for i in range(0, len(ms), chunk):
        mm = ms[i:i + chunk]
        T = np.exp(2j * np.pi * np.outer(mm, u)).sum(axis=1)
        ph = np.outer(mm, th)
        den = np.sin(np.pi * ph); small = np.abs(den) < 1e-12
        num = np.sin(np.pi * ph * L[None, :])
        geo = np.where(small, np.broadcast_to(L, ph.shape), num / np.where(small, 1.0, den))
        G = (np.exp(2j * np.pi * (ph * (L[None, :] - 1) / 2.0 + np.outer(mm, A))) * geo).sum(axis=1)
        out[i:i + chunk] = np.abs(T - G) ** 2
    return out


def complex_TG(P, ms, th, chunk=16):
    """T_m and G_m themselves (complex), for correlation tests."""
    u = P['u']; L = P['L']; A = P['A']
    T = np.empty(len(ms), dtype=complex); G = np.empty(len(ms), dtype=complex)
    for i in range(0, len(ms), chunk):
        mm = ms[i:i + chunk]
        T[i:i + chunk] = np.exp(2j * np.pi * np.outer(mm, u)).sum(axis=1)
        ph = np.outer(mm, th)
        den = np.sin(np.pi * ph); small = np.abs(den) < 1e-12
        num = np.sin(np.pi * ph * L[None, :])
        geo = np.where(small, np.broadcast_to(L, ph.shape), num / np.where(small, 1.0, den))
        G[i:i + chunk] = (np.exp(2j * np.pi * (ph * (L[None, :] - 1) / 2.0 + np.outer(mm, A))) * geo).sum(axis=1)
    return T, G
