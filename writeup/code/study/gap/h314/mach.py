"""P0 machinery check, run BEFORE any clause is registered.

(a) pl.py (copied from h312, which mirrors h280/passlib.py) reproduces passlib's own
    per-passage aggregates at Y = 10^10, and the six published h180/h280 figures.
(b) my own independent c_d / npair_d code reproduces section 357's od.py figures.
"""
import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from pl import perx, narrow_set

TINY = 1e-13


def kernel(t, M):
    """D_M(t) = sum_{m=1}^{M} cos(2 pi m t).  Written independently of h312's DM:
    uses the Dirichlet form with an explicit limit at t = 0."""
    t = t - np.round(t)                      # to [-1/2, 1/2]
    s = np.sin(np.pi * t)
    small = np.abs(s) < TINY
    num = np.sin(np.pi * (2 * M + 1) * t)
    den = 2.0 * np.where(small, 1.0, s)
    return np.where(small, float(M), num / den - 0.5)


def harmonic_sum(u, M):
    """sum_{m<=M} |T_m|^2 by direct evaluation (no kernel)."""
    tot = 0.0
    ph = 2 * np.pi * u
    for m in range(1, M + 1):
        a = m * ph
        tot += np.cos(a).sum() ** 2 + np.sin(a).sum() ** 2
    return tot


def cd(x, u, M, dmax):
    """c_d and npair_d.  Independent of od.py: builds a membership mask and an
    index map, and loops over d with explicit gather."""
    N = len(x)
    lo, hi = int(x.min()), int(x.max())
    span = hi - lo + 1
    idx = np.full(span, -1, dtype=np.int64)
    idx[x - lo] = np.arange(N, dtype=np.int64)
    c = np.zeros(dmax + 1)
    npair = np.zeros(dmax + 1, dtype=np.int64)
    for d in range(1, dmax + 1):
        tgt = x + d - lo
        ok = tgt < span
        j = np.where(ok, idx[np.where(ok, tgt, 0)], -1)
        sel = j >= 0
        n = int(sel.sum())
        npair[d] = n
        if n:
            t = u[j[sel]] - u[sel]
            c[d] = 2.0 * kernel(t, M).sum() / (M * N)
    return c, npair


if __name__ == '__main__':
    rep = {}

    # (a) pl.py against h280/passlib.py at Y = 1e10
    sys.path.insert(0, '../h280')
    import passlib
    Y = 10 ** 10
    pb = passlib.block_passages(Y)
    d = perx(Y)
    same = dict(
        npass=(int(pb['npass']), int(d['npass'])),
        narrow=(int(pb['narrow'].sum()), int(d['narrow'].sum())),
        net=(float(pb['B'][pb['narrow']].sum()), float(d['B'][d['narrow']].sum())),
        absB=(float(np.abs(pb['B'][pb['narrow']]).sum()),
              float(np.abs(d['B'][d['narrow']]).sum())),
        absB_all=(float(np.abs(pb['B']).sum()), float(np.abs(d['B']).sum())),
        rms=(float(np.sqrt((pb['B'][pb['narrow']] ** 2).mean())),
             float(np.sqrt((d['B'][d['narrow']] ** 2).mean()))),
        W=(int(pb['W']), int(d['W'])),
    )
    rep['passlib_vs_pl'] = {k: dict(passlib=v[0], pl=v[1], equal=(v[0] == v[1]))
                            for k, v in same.items()}
    print('(a) pl.py vs h280/passlib.py at Y=1e10')
    for k, v in same.items():
        flag = 'OK ' if v[0] == v[1] else 'DIFF'
        print(f'   {flag} {k:9s} passlib={v[0]!r:28s} pl={v[1]!r}')

    # (b) my c_d against section 357 / h312 od.py at Y = 1e8, M = 2000
    for Yv, M in ((10 ** 8, 2000),):
        dd = perx(Yv)
        x, u, pid, kk = narrow_set(dd)
        N = len(x)
        P = int(dd['narrow'].sum())
        ell = N / P
        dmax = int(4 * ell) + 10
        H = harmonic_sum(u, M)
        R = H / (M * N)
        c, npair = cd(x, u, M, dmax)
        ds = int(np.argmax(c[1:]) + 1)
        top10 = [int(i) for i in np.argsort(-c[1:])[:10] + 1]
        rep['cd_check'] = dict(Y=Yv, M=M, N=N, P=P, ell=ell, W=int(dd['W']),
                               R=R, OD=R - 1.0, sum_cd=float(c.sum()),
                               dstar=ds, c_dstar=float(c[ds]), top10=top10)
        print(f'\n(b) my c_d at Y={Yv}, M={M}   (357: R=1.4170757 OD=0.41708 '
              f'd*=31 P=208 ell=44.35 sum_cd=0.41492)')
        print(f'   N={N} P={P} ell={ell:.2f} W={dd["W"]}')
        print(f'   R={R:.7f}  OD={R-1:.5f}  sum_cd={c.sum():.5f}  d*={ds}  '
              f'c_d*={c[ds]:.5f}')
        print(f'   top10={top10}')
    json.dump(rep, open('mach.json', 'w'), indent=1)
