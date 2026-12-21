#!/usr/bin/env python3
"""Bias test for the all-but-13 excess: mean of E(h) over all 12 classes c of 13 (the rest pinned at 0), by h mod 13, against the rms of a single realisation and of the random-class sieve. Block weights, origin window."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from rough2 import blockweight, sieve, odd_p, x, hs, S, j, z
from hclass3 import resid
i13 = odd_p.index(13); Es = []
for c in range(1, 13):
    cl = [0] * len(odd_p); cl[i13] = c
    E, D = resid(blockweight(sieve(0, cl)), 0, x, hs, S); Es.append(E / np.sqrt(np.maximum(D, 1e-300)))
Es = np.array(Es); ev = hs % 2 == 0; m = Es.mean(axis=0)
rng = np.random.default_rng(36); Er = []
for r in range(4):
    E, D = resid(blockweight(sieve(0, [int(rng.integers(0, p)) for p in odd_p])), 0, x, hs, S); Er.append(E / np.sqrt(np.maximum(D, 1e-300)))
Er = np.array(Er)
print(f"x=2^{j} z={z}: E/sqrt(D), even lags. mean over the 12 classes of 13: rms {np.sqrt(np.mean(m[ev]**2)):.4f}; single realisation rms {np.sqrt(np.mean(Es[:, ev]**2)):.4f}; random sieve rms {np.sqrt(np.mean(Er[:, ev]**2)):.4f}; share of the class-mean in the single realisation energy {np.mean(m[ev]**2)/np.mean(Es[:, ev]**2):.3f}")
for name, mk in (('13 | h', ev & (hs % 13 == 0), ), ('13 nmid h', ev & (hs % 13 != 0))):
    print(f"  {name:10s}: class-mean of E/sqrt D: mean {m[mk].mean():+.4f}, rms {np.sqrt(np.mean(m[mk]**2)):.4f}; single-realisation rms {np.sqrt(np.mean(Es[:, mk]**2)):.4f}; random rms {np.sqrt(np.mean(Er[:, mk]**2)):.4f}")
