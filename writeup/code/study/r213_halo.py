"""Round 213, exploratory (not registered): the halo of a line in the finite sieve.
B_k^z(J) = sum_{1<=j<=J} (1 - j/J) S_k^(z)(j) - J/2 for the sieve by the primes <= z,
S_k^(z)(j) = prod_{p<=z} (1 - nu_p/p)/(1 - 1/p)^2, nu_p = p (p | k, p | j), 1 (p | k, p !| j or p !| k, p | j), 2 else.
z << J: the sum returns to 0 (the line is neutralised by its own halo); J << z: the plateau -Lambda(k)/2.
Results: writeup/data/study/r213_halo.json.  Seconds."""
import json, os
import numpy as np

def primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

def Sz(k, z, J):
    s = np.ones(J + 1)
    for p in primes(z):
        p = int(p); f = (1 - 1 / p) ** 2
        if k % p == 0:
            s *= (1 - 1 / p) / f; s[::p] = 0.0
        elif p == 2:
            s[1::2] = 0.0; s[::2] *= (1 - 1 / p) / f
        else:
            s *= (1 - 2 / p) / f; s[::p] *= (1 - 1 / p) / (1 - 2 / p)
    return s

Js = [10, 30, 100, 300, 1000, 3000, 10 ** 4, 10 ** 5, 10 ** 6]
out = {}
for k in (3, 5, 6, 7):
    for z in (13, 101, 1009, 10 ** 4, 10 ** 6):
        s = Sz(k, z, 10 ** 6); row = []
        for J in Js:
            jj = np.arange(1, J + 1)
            row.append(round(float(np.sum((1 - jj / J) * s[1:J + 1]) - J / 2), 4))
        out['k=%d z=%d' % (k, z)] = row; print(k, z, row)
json.dump({'J': Js, 'B': out}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study', 'r213_halo.json'), 'w'), indent=1)
