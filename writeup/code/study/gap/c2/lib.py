# Smoothed truncated Voronoi for the window sum of d(n) over (x, x+h], edges at half-integers.
import numpy as np, math
G = 0.5772156649015329
def dsieve(N):
    d = np.zeros(N+1, np.int16)
    r = int(math.isqrt(N))
    for i in range(1, r+1):
        d[i*i] += 1
        d[i*(i+1)::i] += 2
    return d
def M(t): return t*math.log(t) + (2*G-1)*t
def Fsm(n, dn, t, w):
    # d(n) * [-sqrt(t/n) Y1(4 pi sqrt(n t))] * exp(-2 pi^2 w^2 n / t), two-term asymptotic Y1
    z = 4*np.pi*np.sqrt(n*t)
    th = z - 0.75*np.pi
    y1 = np.sqrt(2/(np.pi*z))*(np.sin(th) + (3/(8*z))*np.cos(th))
    return -dn*np.sqrt(t/n)*y1*np.exp(-2*np.pi**2*w*w*n/t)
def n_needed(x, hs, w, d, Nmax, chunk=2_000_000):
    """for integer x: windows (x, x+h], h in hs. Returns dict h -> (N_needed, final_err, true)."""
    a = x + 0.5
    edges = [a] + [x + h + 0.5 for h in hs]
    true = {h: int(d[x+1:x+h+1].sum()) for h in hs}
    cum = np.zeros(len(edges))
    last = {h: 0 for h in hs}
    for lo in range(1, Nmax+1, chunk):
        hi = min(Nmax, lo+chunk-1)
        n = np.arange(lo, hi+1, dtype=np.float64); dn = d[lo:hi+1].astype(np.float64)
        C = [cum[i] + np.cumsum(Fsm(n, dn, e, w)) for i, e in enumerate(edges)]
        for j, h in enumerate(hs):
            err = M(edges[j+1]) - M(a) + C[j+1] - C[0] - true[h]
            bad = np.nonzero(np.abs(err) >= 0.5)[0]
            if len(bad): last[h] = lo + int(bad[-1]) + 1
            fin = float(err[-1])
            last[(h, 'fin')] = fin
        cum = np.array([c[-1] for c in C])
    return {h: (last[h], last[(h, 'fin')], true[h]) for h in hs}
def sigma_tail(x, w, d, Nmax):
    """rms of the remaining sum after N (two edges, incoherent), as array over N=1..Nmax (subsampled by caller)"""
    n = np.arange(1, Nmax+1, dtype=np.float64); dn = d[1:Nmax+1].astype(np.float64)
    v = 2 * dn*dn * math.sqrt(x) * n**-1.5 / (4*np.pi**2) * np.exp(-4*np.pi**2*w*w*n/x)
    return np.sqrt(np.cumsum(v[::-1])[::-1])
