"""Independent check of round 182: (1) the constants K_q from the definition (A_q and the local sum over primes to 10^6,
no shortcut formula) against the closed form K + sum_{p | q odd} ((p-2)/(p-1)) ln((p-1)/(p-2)); (2) the gap entropy of
the mod-10 class 1 and of the primes in a sub-window of 2e7 at 1e9 from sympy.primerange with a plain-Python
Miller-Madow estimator against r182's numpy estimator; (3) the normalisation claim mean_m S_q(s m) = s / phi(q) by a
direct average over m <= 10^5 for q = 3, 10.
usage: python3 r182_check.py"""
import math, json, os
import numpy as np
from sympy import primerange
import common as C
import r182

# (1) K_q from the definition
ps = list(primerange(3, 10 ** 6))
K = math.log(2 * math.prod(1 - 1 / (p - 1) ** 2 for p in ps)) + sum(math.log((p - 1) / (p - 2)) / (p - 1) for p in ps)
print('(1) K from the definition (primes to 1e6): %.6f (round 52: 0.762747)' % K)
assert abs(K - 0.762747) < 2e-6
for q in (3, 7, 10, 30):
    odd = [p for p in (3, 5, 7) if q % p == 0]
    A = math.prod(p / (p - 1) for p in [2] + odd) * math.prod(1 - 1 / (p - 1) ** 2 for p in ps if p not in odd)
    Kq = math.log(A) + sum(math.log((p - 1) / (p - 2)) / (p - 1) for p in ps if p not in odd)
    closed = K + sum((p - 2) / (p - 1) * math.log((p - 1) / (p - 2)) for p in odd)
    assert abs(Kq - closed) < 1e-9, (q, Kq, closed)
    print('    K_%d from the definition %.6f = closed form %.6f' % (q, Kq, closed))

# (2) sub-window entropies
L0, W = 10 ** 9, 20_000_000
pr = list(primerange(L0, L0 + W))
P = np.nonzero(C.primes_mask(L0, W))[0].astype(np.int64) + L0
for name, sel in (('primes', None), ('mod 10 class 1', 1)):
    s = [p for p in pr if sel is None or p % 10 == sel]
    g = [b - a for a, b in zip(s, s[1:])]; n = len(g); cnt = {}
    for x in g:
        cnt[x] = cnt.get(x, 0) + 1
    Hp = -sum(c / n * math.log2(c / n) for c in cnt.values()) + (len(cnt) - 1) / (2 * n * math.log(2))
    R = P if sel is None else P[P % 10 == sel]; v, c = np.unique(np.diff(R), return_counts=True); Hn = r182.H_mm(c)
    assert abs(Hp - Hn) < 1e-9 and n == len(R) - 1
    print('(2) %s in [1e9, 1e9 + 2e7): %d gaps, H plain Python %.6f = r182 estimator %.6f bits' % (name, n, Hp, Hn))

# (3) mean of S_q over the grid
for q, s in ((3, 6), (10, 10)):
    odd = [p for p in (3, 5, 7) if q % p == 0]; small = [p for p in ps if p < 2000 and p not in odd]
    A = math.prod(p / (p - 1) for p in [2] + odd) * math.prod(1 - 1 / (p - 1) ** 2 for p in ps if p not in odd)
    m = np.arange(1, 10 ** 5 + 1); Sq = np.full(len(m), A)
    for p in small:
        Sq[m % p == 0] *= (p - 1) / (p - 2)
    phi = 2 if q == 3 else 4
    print('(3) q = %d: mean of S_q(s m) over m <= 1e5 is %.4f, claimed s / phi(q) = %.4f' % (q, Sq.mean(), s / phi))
    assert abs(Sq.mean() / (s / phi) - 1) < 2e-3
