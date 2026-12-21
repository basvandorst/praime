#!/usr/bin/env python3
"""Mirror symmetry without multiplicative closure. Two-class sieves at the origin window [1, x], odd n, primes 3..z:
 (A) classes {a_p, -a_p}, random a_p in [1, p-1]: pattern mirror-symmetric about 0, not multiplicatively closed, 0 survives.
 (B) classes {a_p, b_p} random distinct, both nonzero: no symmetry.
 (C) classes {0, a_p}, random a_p: contains the anchor class, not symmetric.
Same density (two classes per prime). Main term with the exact truncated two-class singular series per configuration.
Block weights, W = 2310 conditioning. nreal realisations each; e = sum E^2 / sum D."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import resid
from sympy import primerange
j = int(sys.argv[1]); z = int(sys.argv[2]); nreal = int(sys.argv[3])
x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
odd_p = list(primerange(3, z + 1))
rng = np.random.default_rng(2024)
BLK = 1 << 15
def blockweight(s):
    cnt = s.reshape(-1, BLK).sum(1).astype(np.float64); dens = np.maximum(cnt, 1) / BLK
    centres = (np.arange(len(cnt)) + 0.5) * BLK
    return np.where(s, 1.0 / np.interp(np.arange(len(s)) + 0.5, centres, dens), 0.0)
def tail2(classes):
    logS = np.zeros(len(hs))
    for p, (a, b) in zip(odd_p, classes):
        if p <= 11: continue
        hm = hs % p
        r1, r2, r3, r4 = a % p, b % p, (a - hm) % p, (b - hm) % p
        nu = 2 + (r3 != r1) * (r3 != r2) + (r4 != r1) * (r4 != r2) * (r4 != r3)
        logS += np.log(1 - nu / p) - 2 * math.log(1 - 2 / p)
    return np.exp(logS)
def sieve2(classes):
    n = np.arange(1, x + 1); s = (n & 1).astype(bool)
    for p, (a, b) in zip(odd_p, classes):
        r = n % p; s &= (r != a % p) & (r != b % p)
    return s
res = {'A': [], 'B': [], 'C': []}
for r in range(nreal):
    A = [(int(a), -int(a)) for a in [rng.integers(1, p) for p in odd_p]]
    B = []
    for p in odd_p:
        a = int(rng.integers(1, p)); b = int(rng.integers(1, p))
        while b == a: b = int(rng.integers(1, p))
        B.append((a, b))
    C = [(0, int(rng.integers(1, p))) for p in odd_p]
    for key, cl in (('A', A), ('B', B), ('C', C)):
        s = sieve2(cl); E, D = resid(blockweight(s), 0, x, hs, tail2(cl))
        res[key].append(float(np.sum(E ** 2) / np.sum(D)))
print(f"x=2^{j} z={z} two-class sieves at the origin, {nreal} realisations (mean +- se, sd1):")
for key, name in (('A', 'symmetric {a,-a}'), ('B', 'random {a,b}'), ('C', 'anchor+random {0,a}')):
    v = np.array(res[key]); print(f"  {name:22s} e = {v.mean():.5f} +- {v.std(ddof=1)/math.sqrt(nreal):.5f} (sd1 {v.std(ddof=1):.5f})")
a, b = np.mean(res['A']), np.mean(res['B']); print(f"  A/B = {a/b:.4f}   C/B = {np.mean(res['C'])/b:.4f}")
