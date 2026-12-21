#!/usr/bin/env python3
"""all-but-13 excess and all-pinned deficit at fixed u = ln x / ln z (block weights, origin window)."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from rough2 import blockweight, stats, sieve, odd_p, x, hs, S, j, z
from hclass3 import resid
rng = np.random.default_rng(35); nreal = 6; i13 = odd_p.index(13)
E, D = resid(blockweight(sieve(0, [0] * len(odd_p))), 0, x, hs, S); e_all = stats(E, D)[0]
er = []; ea = []
for r in range(nreal):
    E, D = resid(blockweight(sieve(0, [int(rng.integers(0, p)) for p in odd_p])), 0, x, hs, S); er.append(stats(E, D)[0])
    cl = [0] * len(odd_p); cl[i13] = int(rng.integers(1, 13))
    E, D = resid(blockweight(sieve(0, cl)), 0, x, hs, S); ea.append(stats(E, D)[0])
print(f"x=2^{j} z={z} u={j*math.log(2)/math.log(z):.2f}: all pinned/random {e_all/np.mean(er):.3f}; all-but-13/random {np.mean(ea)/np.mean(er):.3f} (+-{np.std(ea,ddof=1)/math.sqrt(nreal)/np.mean(er):.3f})")
