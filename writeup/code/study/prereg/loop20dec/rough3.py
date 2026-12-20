#!/usr/bin/env python3
"""Profile of the pinned-sieve origin deficit: windows [d+1, d+x] at d = k x, and the symmetric window [-x/2, x/2]."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import resid, tail_z
from rough2 import blockweight, stats, sieve, odd_p, x, hs, S, j, z
ks = [0, 0.125, 0.25, 0.5, 1, 2, 4, 16, 256]
print(f"x=2^{j} z={z}: pinned sieve, window [kx+1, (k+1)x], block weights; e and r3")
for k in ks:
    y0 = int(k * x)
    s = sieve(y0, [0] * len(odd_p))
    E, D = resid(blockweight(s), y0, x, hs, S); e, r = stats(E, D)
    print(f"k={k:<6g} e={e:.4f} r3={r:.4f}", flush=True)
# symmetric window about 0: integers -x/2..x/2-1 (0 excluded automatically since 0 is even)
n = np.arange(-x // 2, x // 2); s = (n & 1).astype(bool)
for p in odd_p: s &= (n % p != 0)
# resid() builds residues from y0+1..y0+x; emulate with y0 = -x/2 - 1
E, D = resid(blockweight(s), -x // 2 - 1, x, hs, S); e, r = stats(E, D)
print(f"symmetric [-x/2, x/2): e={e:.4f} r3={r:.4f}")
