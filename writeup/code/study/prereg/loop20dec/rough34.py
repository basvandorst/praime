#!/usr/bin/env python3
"""Partial-pinning excess as a function of the one prime left out (random class), block weights, origin window."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from rough2 import blockweight, stats, sieve, odd_p, x, hs, S, j, z
from hclass3 import resid
rng = np.random.default_rng(34); nreal = 6
E, D = resid(blockweight(sieve(0, [0] * len(odd_p))), 0, x, hs, S); e_all = stats(E, D)[0]
er = []
for r in range(nreal):
    E, D = resid(blockweight(sieve(0, [int(rng.integers(0, p)) for p in odd_p])), 0, x, hs, S); er.append(stats(E, D)[0])
e_rand = np.mean(er)
print(f"x=2^{j} z={z}: all pinned/random = {e_all/e_rand:.3f}; all-but-p / random for the prime p left out (mean over {nreal} classes):")
out = []
for p in [q for q in odd_p if q >= 13]:
    if p not in (13, 17, 19, 23, 29, 31, 37, 43, 53, 61, 71, 89, 113, 127): continue
    i = odd_p.index(p); es = []
    for r in range(nreal):
        cl = [0] * len(odd_p); cl[i] = int(rng.integers(1, p))
        E, D = resid(blockweight(sieve(0, cl)), 0, x, hs, S); es.append(stats(E, D)[0])
    out.append(f"p={p}: {np.mean(es)/e_rand:.3f}")
print('  ' + '  '.join(out))
