#!/usr/bin/env python3
"""Profile of the partial-pinning excess: all primes pinned except 13 (random class), windows [kx+1,(k+1)x]; against random-class windows at the same k."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from rough2 import blockweight, stats, sieve, odd_p, x, hs, S, j, z
from hclass3 import resid
rng = np.random.default_rng(31); nreal = 8; i13 = odd_p.index(13)
print(f"x=2^{j} z={z}: all-but-13 pinned vs random classes, by window shift k (mean +- se over {nreal} realisations)")
for k in (0, 0.25, 1, 4, 16, 64):
    y0 = int(k * x); ea = []; er = []
    for r in range(nreal):
        cl = [0] * len(odd_p); cl[i13] = int(rng.integers(1, 13))
        E, D = resid(blockweight(sieve(y0, cl)), y0, x, hs, S); ea.append(stats(E, D)[0])
        E, D = resid(blockweight(sieve(y0, [int(rng.integers(0, p)) for p in odd_p])), y0, x, hs, S); er.append(stats(E, D)[0])
    E, D = resid(blockweight(sieve(y0, [0] * len(odd_p))), y0, x, hs, S); ep = stats(E, D)[0]
    print(f"  k={k:<5g}: all-but-13 {np.mean(ea):.4f}+-{np.std(ea,ddof=1)/math.sqrt(nreal):.4f}  random {np.mean(er):.4f}+-{np.std(er,ddof=1)/math.sqrt(nreal):.4f}  all pinned {ep:.4f}   ratios {np.mean(ea)/np.mean(er):.3f} / {ep/np.mean(er):.3f}")
