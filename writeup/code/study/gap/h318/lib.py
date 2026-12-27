import numpy as np
from sympy import primerange

PS = [2, 3, 5, 7, 11, 13]

def runmed(v, w=11):
    n = len(v); out = np.empty(n)
    h = w // 2
    for i in range(n):
        out[i] = np.median(v[max(0, i-h):min(n, i+h+1)])
    return out

def detrend(ds, c, mode='median'):
    v = c[ds]
    if mode == 'median':
        return v - runmed(v)
    p = np.polyfit(ds, v, 2)
    return v - np.polyval(p, ds)

def Sfun(d):
    """sum_{p | d, p < d} 1/p over ALL primes p dividing d (not only small)."""
    s = 0.0; m = d; p = 2
    while p * p <= m:
        if m % p == 0:
            if p < d: s += 1.0 / p
            while m % p == 0: m //= p
        p += 1 if p == 2 else 2
    if m > 1 and m < d: s += 1.0 / m
    return s

def Mfun(d):
    """prod_{p | d, p < d} (1 - 2/p)."""
    r = 1.0; m = d; p = 2
    while p * p <= m:
        if m % p == 0:
            if p < d: r *= (1.0 - 2.0 / p)
            while m % p == 0: m //= p
        p += 1 if p == 2 else 2
    if m > 1 and m < d: r *= (1.0 - 2.0 / m)
    return r

def pdiv(d, p):
    return d % p == 0 and p < d

def legendre(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def zgap(r, mask):
    """z of mean(r[mask]) - mean(r[~mask]), Welch."""
    a, b = r[mask], r[~mask]
    if len(a) < 2 or len(b) < 2: return float('nan'), len(a), len(b)
    se = np.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
    return float((a.mean() - b.mean())/se) if se > 0 else float('nan'), len(a), len(b)
