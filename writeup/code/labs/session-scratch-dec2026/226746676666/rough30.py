#!/usr/bin/env python3
"""Which primes carry the pinned deficit: pin the classes of a subset of the primes <= z at 0, random classes for the rest; origin window; block weights."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from rough2 import blockweight, stats, sieve, odd_p, x, hs, S, j, z
from hclass3 import resid
rng = np.random.default_rng(21); nreal = 10
def run(pinned):
    es = []
    for r in range(nreal):
        cl = [0 if p in pinned else int(rng.integers(0, p)) for p in odd_p]
        E, D = resid(blockweight(sieve(0, cl)), 0, x, hs, S); es.append(stats(E, D)[0])
    return np.mean(es), np.std(es, ddof=1) / math.sqrt(nreal)
allp = set(odd_p)
E, D = resid(blockweight(sieve(0, [0] * len(odd_p))), 0, x, hs, S); e_all = stats(E, D)[0]
e_none = run(set())
print(f"x=2^{j} z={z}: all pinned e={e_all:.4f}; none pinned (random) {e_none[0]:.4f}+-{e_none[1]:.4f}; relative deficit of all-pinned {100*(e_all/e_none[0]-1):+.1f} %")
for name, sub in (('p <= 11 (inside W)', {p for p in odd_p if p <= 11}), ('p <= 31', {p for p in odd_p if p <= 31}), ('p > 31', {p for p in odd_p if p > 31}), ('p > 61', {p for p in odd_p if p > 61}), ('13 <= p <= 61', {p for p in odd_p if 13 <= p <= 61}), ('all but 13', allp - {13}), ('all but 127', allp - {127}), ('all but 13 and 127', allp - {13, 127})):
    m, se = run(sub); print(f"  pinned {name:20s}: e = {m:.4f} +- {se:.4f}  ({100*(m/e_none[0]-1):+.1f} % vs random)")
