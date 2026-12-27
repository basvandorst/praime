import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from narrow import narrow_u

def Tm(u, m):
    ph = np.mod(m * u, 1.0) * (2 * math.pi)
    return np.cos(ph).sum(), np.sin(ph).sum()

def absT2(u, m):
    a, b = Tm(u, m)
    return a * a + b * b

def sweep(Y, Xf=1.0, Mcum=2000, nsamp=256, seed=310, oct_mult=8):
    d = narrow_u(Y, Xf=Xf)
    u = d['u']; N = len(u)
    rng = np.random.default_rng(seed)
    # cumulative, all m <= Mcum
    tot = 0.0
    for m in range(1, Mcum + 1):
        tot += absT2(u, m)
    R_cum = tot / (Mcum * N)
    # dyadic octaves (M/2, M], M = 2 .. >= oct_mult*N
    J = int(math.ceil(math.log2(oct_mult * N)))
    rows = []
    for e in range(1, J + 1):
        M = 2 ** e
        lo, hi = M // 2 + 1, M
        L = hi - lo + 1
        if L <= nsamp:
            ms = np.arange(lo, hi + 1)
        else:
            ms = np.unique(rng.integers(lo, hi + 1, size=nsamp))
        vals = np.array([absT2(u, int(m)) for m in ms]) / N
        rows.append(dict(M=M, n=int(len(ms)), R=float(vals.mean()),
                         Rmax=float(vals.max()), MoverN=M / N))
    return d, u, N, R_cum, rows

if __name__ == '__main__':
    Y = int(sys.argv[1]); tag = sys.argv[2]
    d, u, N, R_cum, rows = sweep(Y)
    out = dict(Y=Y, N=N, X=d['X'], npass=d['npass'], narrow=d['nnarrow'],
               R_cum_2000=R_cum, octaves=rows)
    json.dump(out, open('oct_%s.json' % tag, 'w'), indent=1)
    print('Y=%d  |N|=%d  R_cum(2000)=%.4f' % (Y, N, R_cum))
    print(' %-9s %-6s %-8s %-8s %s' % ('M', 'n', 'R_oct', 'Rmax', 'M/|N|'))
    for r in rows:
        print(' %-9d %-6d %-8.4f %-8.2f %.4g' % (r['M'], r['n'], r['R'], r['Rmax'], r['MoverN']))
