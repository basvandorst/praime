"""P2: the pair-count reduction, checked as an identity. P3/P4 at small Y."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pl import xlevel

TWO_PI = 2.0 * math.pi

def tm(u, M):
    ang = TWO_PI * np.mod(u, 1.0)
    out = np.empty(M + 1)
    out[0] = u.size
    for m in range(1, M + 1):
        t = m * ang
        out[m] = math.hypot(np.cos(t).sum(), np.sin(t).sum())
    return out

def pairsum(u, M, chunk=2000):
    """sum_{x,x'} D_M(u_x-u_x'), D_M(t)=sin((2M+1)pi t)/(2 sin(pi t)) - 1/2, exact at t=0 -> M."""
    n = u.size
    tot = 0.0
    for lo in range(0, n, chunk):
        hi = min(n, lo + chunk)
        d = np.mod(u[lo:hi, None] - u[None, :], 1.0)
        s = np.sin(math.pi * d)
        with np.errstate(divide='ignore', invalid='ignore'):
            val = np.sin((2 * M + 1) * math.pi * d) / (2.0 * s) - 0.5
        val[np.abs(s) < 1e-12] = M
        tot += float(val.sum())
    return tot

def paircount(u, delta):
    """#{(x,x'): x!=x', ||u_x-u_x'|| <= delta}, by sorting, exact integer."""
    v = np.sort(np.mod(u, 1.0))
    n = v.size
    ext = np.concatenate([v, v + 1.0])
    # for each i, how many j>i (in the doubled array, within one period) with ext[j]-v[i] <= delta
    r = np.searchsorted(ext, v + delta, side='right') - np.arange(1, n + 1)
    return int(2 * r.sum())

def absL(u, M, chunk=2000):
    """sum_{x!=x'} min(M, 1/(2||u_x-u_x'||))."""
    n = u.size
    tot = 0.0
    for lo in range(0, n, chunk):
        hi = min(n, lo + chunk)
        d = np.mod(u[lo:hi, None] - u[None, :], 1.0)
        d = np.minimum(d, 1.0 - d)
        np.fill_diagonal(d[:, lo:hi], np.inf)
        tot += float(np.minimum(M, 1.0 / (2.0 * d)).sum())
    return tot

if __name__ == '__main__':
    out = []
    for Y, M in ((10**6, 200), (10**7, 400)):
        d = xlevel(Y)
        u = d['u'][d['narrow_x']]
        n = u.size
        T = tm(u, M)
        direct = float((T[1:] ** 2).sum())
        viapair = pairsum(u, M)
        rel = abs(direct - viapair) / direct
        npc = paircount(u, 1.0 / M)
        Lv = absL(u, M)
        out.append(dict(Y=Y, M=M, nN=n, direct=direct, viapair=viapair, rel=rel,
                        Npair=npc, lower=n * n / M - n, Q3=npc * M / (2.0 * n * n),
                        L=Lv, L_over_MN=Lv / (M * n),
                        Q4=Lv * M / (n * n * (1 + math.log(M))),
                        pred_L_over_MN=n * (1 + math.log(M)) / M,
                        R=direct / (M * n)))
        print(out[-1])
    json.dump(out, open('ident.json', 'w'), indent=1)
