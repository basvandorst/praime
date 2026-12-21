#!/usr/bin/env python3
"""Artefact check of the partial-pinning excess (8q) with the projection method of rough22 (constant weights, K smooth modes removed)
instead of block weights. Patterns: all pinned, all but 13 pinned, random classes; origin window. usage: rough33.py j z K nreal"""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import tail_z, W
from sympy import primerange
j, z, K, nreal = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
x = 1 << j; H = x // 2; hs = np.arange(1, H + 1); odd_p = list(primerange(3, z + 1)); S = tail_z(hs, z)
def energy(f, y0):
    N = 1
    while N < 2 * x: N <<= 1
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[:H + 1]
    F2 = np.fft.rfft(f ** 2, N); D = np.fft.irfft(F2 * np.conj(F2), N)[:H + 1]
    n = np.arange(y0 + 1, y0 + x + 1); Na = np.bincount(n % W, weights=f, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    main = Cw[hs % W] * (W / x) * (1 - hs / x) * S; E = R[hs] - main
    t = hs / x; base = main / (1 - t); B = np.stack([base * t ** k for k in range(K + 1)], axis=1)
    beta, *_ = np.linalg.lstsq(B, E, rcond=None); Er = E - B @ beta
    return float(np.sum(Er ** 2) / np.sum(D[hs])), float(np.sum(E ** 2) / np.sum(D[hs]))
def sieve(cl):
    n = np.arange(1, x + 1); s = (n & 1).astype(bool)
    for p, c in zip(odd_p, cl): s &= (n % p != c)
    return s.astype(np.float64)
rng = np.random.default_rng(33); i13 = odd_p.index(13)
ep = energy(sieve([0] * len(odd_p)), 0)
ea = [energy(sieve([0] * i13 + [int(rng.integers(1, 13))] + [0] * (len(odd_p) - i13 - 1)), 0) for _ in range(nreal)]
er = [energy(sieve([int(rng.integers(0, p)) for p in odd_p]), 0) for _ in range(nreal)]
for name, idx in (('projected', 0), ('raw', 1)):
    a = np.array([v[idx] for v in ea]); r = np.array([v[idx] for v in er])
    print(f"x=2^{j} z={z} K={K} {name:9s}: all pinned {ep[idx]:.4f}  all-but-13 {a.mean():.4f}+-{a.std(ddof=1)/math.sqrt(nreal):.4f}  random {r.mean():.4f}+-{r.std(ddof=1)/math.sqrt(nreal):.4f}  ratios {ep[idx]/r.mean():.3f} / {a.mean()/r.mean():.3f}")
