"""Machinery inputs (descriptive, pre-registration): adjacency bookkeeping and same-k fraction.
No correlation statistic is computed here."""
import sys, math, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h280')

def runs_of(Y, Xf=1.0):
    X = int(Xf * math.isqrt(Y))
    gmin = Y / (2.0 * X)**3
    W = int(1.145 * gmin**(-1/3)) + 2
    out = {kk: [] for kk in ('k','n','j','B','L','x0','x1')}
    lo = X + 1; carry = None
    while lo <= 2 * X:
        hi = min(2 * X, lo + 400_000 - 1)
        xs = np.arange(lo, hi + 1, dtype=np.int64); x2 = xs * xs
        alpha = (Y % xs) / xs; beta = (Y % x2) / x2
        gamma = Y / xs.astype(np.float64)**3
        best = np.full(xs.shape, np.inf); kmin = np.ones(xs.shape, dtype=np.int64)
        for k in range(1, W + 1):
            t = np.mod(k * beta, 1.0)
            v = (k * k) * gamma + np.minimum(t, 1.0 - t)
            u = v < best; best[u] = v[u]; kmin[u] = k
        u = alpha - (1.0 - best)
        psi = (u - np.floor(u)) - 0.5
        k = kmin; j = np.rint(k * beta).astype(np.int64) % k
        n = np.rint(Y / x2.astype(np.float64) - j / k).astype(np.int64)
        key = k * 10**12 + n * 10**6 + j
        if carry is not None:
            key = np.r_[carry[0], key]; psi = np.r_[carry[1], psi]; xs = np.r_[carry[2], xs]
        chg = np.r_[True, key[1:] != key[:-1]]
        rid = np.cumsum(chg) - 1
        nr = rid[-1] + 1
        Bs = np.bincount(rid, weights=psi, minlength=nr)
        Ls = np.bincount(rid, minlength=nr)
        kr = k[chg] if carry is None else np.r_[carry[3], k][chg]
        # recompute k,n,j at run starts from key to be safe
        ks = (key[chg] // 10**12); ns = (key[chg] // 10**6) % 10**6; js = key[chg] % 10**6
        x0 = xs[chg]; x1 = np.r_[xs[chg][1:] - 1, xs[-1]]
        # hold the last run back as carry (it may continue into next chunk)
        if hi < 2 * X:
            m = nr - 1
            sel = rid == m
            carry = (key[sel], psi[sel], xs[sel], k[sel] if carry is None else k[sel])
            sl = slice(0, m)
        else:
            carry = None; sl = slice(0, nr)
        out['k'] += list(ks[sl]); out['n'] += list(ns[sl]); out['j'] += list(js[sl])
        out['B'] += list(Bs[sl]); out['L'] += list(Ls[sl])
        out['x0'] += list(x0[sl]); out['x1'] += list(x1[sl])
        lo = hi + 1
    d = {kk: np.array(v) for kk, v in out.items()}
    xc = 0.5 * (d['x0'] + d['x1'])
    d['gp'] = Y / xc**3
    d['narrow'] = d['k'] > 0.44 * d['gp']**(-1/6)
    d['Y'] = Y
    return d

for Y in (10**9, 10**10):
    d = runs_of(Y)
    nar = d['narrow']
    k = d['k']
    # adjacency among consecutive narrow runs
    idx = np.where(nar)[0]
    adj = idx[1:][ (idx[1:] - idx[:-1]) == 1 ]   # pairs of runs adjacent in x, both narrow
    i0 = adj - 1
    same = (k[i0] == k[adj])
    print("Y=%d: runs %d narrow %d | x-adjacent narrow pairs %d | same-k frac %.4f | same-k & |dj|=1 frac %.4f"
          % (Y, len(k), int(nar.sum()), len(adj), same.mean(),
             (same & (np.abs(d['j'][i0].astype(np.int64) - d['j'][adj].astype(np.int64)) == 1)).mean()))
    print("   L/k median %.3f ; frac L<k %.3f ; mean turns L//k %.2f"
          % (np.median(d['L'][nar]/k[nar]), (d['L'][nar] < k[nar]).mean(), (d['L'][nar]//k[nar]).mean()))
