#!/usr/bin/env python3
"""Single-lattice toy: only the primes <= z sieve (z = 13 or 17), others absent; classes of p <= 11 at 0 (inside W).
z = 13: e for a_13 = 0..12.  z = 17: e for (a_13, a_17) = (0,0), (0,r), (r,0), (r,r) over 12 random r."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import resid, tail_z
from rough2 import blockweight, stats, sieve, odd_p, x, hs, S, j, z
rng = np.random.default_rng(5)
base = [0] * len(odd_p)
if z == 13:
    vals = []
    for a in range(13):
        cl = list(base); cl[-1] = a
        E, D = resid(blockweight(sieve(0, cl)), 0, x, hs, S); vals.append(stats(E, D)[0])
    vals = np.array(vals)
    print(f"x=2^{j} z=13: e(a_13) = " + ' '.join(f'{v:.5f}' for v in vals))
    print(f"   a=0: {vals[0]:.5f}; mean over a != 0: {vals[1:].mean():.5f} +- {vals[1:].std(ddof=1)/math.sqrt(12):.5f}; ratio {vals[0]/vals[1:].mean():.4f}")
else:
    i13 = odd_p.index(13); i17 = odd_p.index(17)
    res = {k: [] for k in ['00', '0r', 'r0', 'rr']}
    for r in range(12):
        a13 = int(rng.integers(1, 13)); a17 = int(rng.integers(1, 17))
        for key, (u, v) in {'00': (0, 0), '0r': (0, a17), 'r0': (a13, 0), 'rr': (a13, a17)}.items():
            cl = list(base); cl[i13] = u; cl[i17] = v
            E, D = resid(blockweight(sieve(0, cl)), 0, x, hs, S); res[key].append(stats(E, D)[0])
    print(f"x=2^{j} z=17 (a_13, a_17): " + '  '.join(f"{k}: {np.mean(v):.5f}+-{np.std(v,ddof=1)/math.sqrt(12):.5f}" for k, v in res.items()))
