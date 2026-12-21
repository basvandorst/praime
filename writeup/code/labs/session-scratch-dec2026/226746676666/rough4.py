#!/usr/bin/env python3
"""Is the pinned-sieve deficit additive over primes? For each odd prime p <= z: pin all other classes at 0,
vary a_p over all residues; delta_p = e(a_p = 0) - mean_{a_p} e. Compare sum_p delta_p with (pinned - random mean)."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import resid, tail_z
from rough2 import blockweight, stats, sieve, odd_p, x, hs, S, j, z
rng = np.random.default_rng(3)
s0 = sieve(0, [0] * len(odd_p)); E, D = resid(blockweight(s0), 0, x, hs, S); e0, _ = stats(E, D)
rand = []
for r in range(12):
    s = sieve(0, [int(rng.integers(0, p)) for p in odd_p]); E, D = resid(blockweight(s), 0, x, hs, S); rand.append(stats(E, D)[0])
emean = float(np.mean(rand))
print(f"x=2^{j} z={z}: pinned e0={e0:.5f}, random mean {emean:.5f} +- {np.std(rand,ddof=1)/math.sqrt(12):.5f}; deficit {e0-emean:+.5f} ({100*(e0-emean)/emean:+.1f} %)")
tot = 0.0
print(" p   e(a_p=0)   mean over a_p (n)   delta_p    cumulative sum")
for i, p in enumerate(odd_p):
    vals = []
    aset = range(p) if p <= 23 else sorted(set([0] + list(rng.integers(1, p, 12))))
    for a in aset:
        cl = [0] * len(odd_p); cl[i] = a
        s = sieve(0, cl); E, D = resid(blockweight(s), 0, x, hs, S); vals.append(stats(E, D)[0])
    vals = np.array(vals); d = vals[0] - vals.mean(); tot += d
    print(f"{p:3d}  {vals[0]:.5f}   {vals.mean():.5f} ({len(vals)})   {d:+.5f}   {tot:+.5f}", flush=True)
print(f"sum of single-prime deltas {tot:+.5f} vs full deficit {e0-emean:+.5f}")
