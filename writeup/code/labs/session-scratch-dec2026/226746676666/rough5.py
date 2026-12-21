#!/usr/bin/env python3
"""Shape function: pinned sieve with common anchor at t*x relative to the window [1, x]; e(t)/far."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import resid, tail_z
from rough2 import blockweight, stats, odd_p, x, hs, S, j, z
far = float(sys.argv[4])
ts = [-1, -0.5, -0.25, -0.125, -1/32, 0, 1/32, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1, 1 + 1/32, 1.125, 1.25, 1.5, 2]
print(f"x=2^{j} z={z}: anchor at t*x (all classes = anchor mod p), window [1, x]; e/far (far = {far})")
n = np.arange(1, x + 1)
for t in ts:
    y0 = int(round(t * x))
    s = (n & 1).astype(bool) if y0 % 2 == 0 else ((n + 1) & 1).astype(bool)  # remove the class of the anchor mod 2 as well
    for p in odd_p: s &= ((n - y0) % p != 0)
    E, D = resid(blockweight(s), 0, x, hs, S); e, r = stats(E, D)
    print(f"t={t:<7g} e/far={e/far:.4f}  r3={r:.4f}", flush=True)
