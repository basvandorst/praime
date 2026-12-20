#!/usr/bin/env python3
"""Where in h is the pinned deficit? E^2/D in 16 bins of h, pinned vs mean of 12 random-class sieves (origin window)."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import resid, tail_z
from rough2 import blockweight, sieve, odd_p, x, hs, S, j, z
rng = np.random.default_rng(9)
nb = 16; H = hs[-1]; edges = np.linspace(0, H, nb + 1)
def binned(E, D):
    return np.array([np.sum(E[(hs > edges[b]) & (hs <= edges[b + 1])] ** 2) / np.sum(D[(hs > edges[b]) & (hs <= edges[b + 1])]) for b in range(nb)])
E, D = resid(blockweight(sieve(0, [0] * len(odd_p))), 0, x, hs, S); vp = binned(E, D)
vr = []
for r in range(12):
    E, D = resid(blockweight(sieve(0, [int(rng.integers(0, p)) for p in odd_p])), 0, x, hs, S); vr.append(binned(E, D))
vr = np.array(vr)
print(f"x=2^{j} z={z}: h-bin   pinned   random mean +- se   ratio")
for b in range(nb):
    print(f"{int(edges[b]):>7d}-{int(edges[b+1]):<7d} {vp[b]:.4f}   {vr[:,b].mean():.4f} +- {vr[:,b].std(ddof=1)/math.sqrt(12):.4f}   {vp[b]/vr[:,b].mean():.3f}")
