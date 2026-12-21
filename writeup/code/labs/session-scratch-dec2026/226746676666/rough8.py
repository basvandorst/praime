#!/usr/bin/env python3
"""Robustness: the pinned deficit with W = 210 instead of 2310 (z = 128, x = 2^20)."""
import numpy as np, sys, math
sys.path.insert(0, '.')
import hclass3
hclass3.W = 210
from hclass3 import resid
from rough2 import blockweight, stats, sieve, odd_p, x, hs, S, j, z
rng = np.random.default_rng(77)
E, D = resid(blockweight(sieve(0, [0] * len(odd_p))), 0, x, hs, S); e0 = stats(E, D)[0]
tr = []; rd = []
for r in range(10):
    y0 = int(rng.integers(1 << 28, 1 << 30)); E, D = resid(blockweight(sieve(y0, [0] * len(odd_p))), y0, x, hs, S); tr.append(stats(E, D)[0])
    E, D = resid(blockweight(sieve(0, [int(rng.integers(0, p)) for p in odd_p])), 0, x, hs, S); rd.append(stats(E, D)[0])
print(f"W=210 x=2^{j} z={z}: pinned {e0:.4f}, translates {np.mean(tr):.4f}+-{np.std(tr,ddof=1)/math.sqrt(10):.4f}, random {np.mean(rd):.4f}+-{np.std(rd,ddof=1)/math.sqrt(10):.4f}; d = {100*(e0/np.mean(tr)-1):+.1f} %")
