"""OD(M) two ways, and the per-separation decomposition c_d."""
import numpy as np, math, sys, json
sys.path.insert(0, '.')
from pl import perx, narrow_set

TINY = 1e-13

def DM(t, M):
    """sum_{m=1}^{M} cos(2 pi m t), vectorised, exact closed form."""
    s = np.sin(np.pi * t)
    out = np.where(np.abs(s) < TINY, float(M),
                   np.sin((2 * M + 1) * np.pi * t) / (2 * np.where(np.abs(s) < TINY, 1.0, s)) - 0.5)
    return out

def harmonics(u, M):
    """|T_m|^2 for m = 1..M."""
    T2 = np.empty(M)
    ph = 2 * np.pi * u
    for m in range(1, M + 1):
        a = m * ph
        T2[m - 1] = np.cos(a).sum() ** 2 + np.sin(a).sum() ** 2
    return T2

def cd_profile(x, u, M, dmax):
    """c_d for d = 1..dmax, normalised so sum_d c_d = OD."""
    N = len(x)
    lo, hi = x.min(), x.max()
    pos = np.zeros(hi - lo + 1, dtype=np.int64) - 1
    pos[x - lo] = np.arange(N)
    c = np.zeros(dmax + 1)
    npair = np.zeros(dmax + 1, dtype=np.int64)
    for d in range(1, dmax + 1):
        xp = x + d
        ok = (xp <= hi)
        idx = np.full(N, -1, dtype=np.int64)
        idx[ok] = pos[xp[ok] - lo]
        sel = idx >= 0
        if not sel.any():
            continue
        t = u[idx[sel]] - u[sel]
        c[d] = 2.0 * DM(t, M).sum() / (M * N)
        npair[d] = int(sel.sum())
    return c, npair

if __name__ == '__main__':
    Y = int(sys.argv[1]); M = int(sys.argv[2]); dmax = int(sys.argv[3])
    d = perx(Y)
    x, u, pid, kk = narrow_set(d)
    N = len(x)
    T2 = harmonics(u, M)
    R = T2.sum() / (M * N)
    c, npair = cd_profile(x, u, M, dmax)
    dstar = int(np.argmax(c[1:]) + 1)
    out = dict(Y=Y, M=M, N=int(N), P=int(d['narrow'].sum()), W=int(d['W']),
               R=float(R), OD=float(R - 1), OD_from_cd=float(c.sum()),
               dstar=dstar, c_dstar=float(c[dstar]),
               mean_ell=float(N / d['narrow'].sum()),
               top10=[[int(i), float(c[i])] for i in np.argsort(-c[1:])[:10] + 1])
    print(json.dumps(out, indent=1))
    json.dump({**out, 'c': c.tolist()}, open(f'od_{Y}_{M}.json', 'w'))
