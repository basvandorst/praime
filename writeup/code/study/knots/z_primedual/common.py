# Shared pieces: cell geometry, odd squarefree moduli, spf sieve, Jacobi columns, sieved windows.
import numpy as np, math
from sympy import primerange

def spf_sieve(n):
    spf = np.zeros(n + 1, dtype=np.int64)
    for q in range(2, int(n ** 0.5) + 1):
        if spf[q] == 0:
            sel = np.arange(q * q, n + 1, q); z = spf[sel] == 0; spf[sel[z]] = q
    idx = np.nonzero(spf == 0)[0]; spf[idx] = idx
    spf[0] = 1; spf[1] = 1
    return spf

def factor(k, spf):
    f = []
    while k > 1:
        q = int(spf[k]); f.append(q)
        while k % q == 0: k //= q
    return f

def odd_squarefree(lo, hi, spf):
    ks = np.arange(lo | 1, hi, 2, dtype=np.int64)
    ok = np.ones(len(ks), dtype=bool)
    for q in primerange(3, int(hi ** 0.5) + 1):
        q2 = q * q; start = (-int(ks[0])) % q2
        # ks are odd with step 2: multiples of q2 among them
        for s in range(start, len(ks) * 2, q2):
            if s % 2 == 0: ok[s // 2] = False
    return ks[ok]

_tabs = {}
def legendre_table(q):
    if q in _tabs: return _tabs[q]
    t = np.full(q, -1, dtype=np.int8); t[(np.arange(1, q, dtype=np.int64) ** 2) % q] = 1; t[0] = 0
    if q < 20000: _tabs[q] = t
    return t

def jacobi_col(k, js, spf):
    v = np.ones(len(js), dtype=np.int8)
    for q in factor(int(k), spf):
        v = v * legendre_table(q)[js % q]
    return v

def cell(x1, x2):
    xc = (x1 * x2) ** 0.5
    js = np.arange(x1, x2, dtype=np.int64); js = js[js % 4 == 1]
    return xc, js

def sieve_mask(js, z):
    m = np.ones(len(js), dtype=bool)
    for q in primerange(3, z + 1): m &= (js % q != 0)
    return m
