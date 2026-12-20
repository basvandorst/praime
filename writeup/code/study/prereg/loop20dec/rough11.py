#!/usr/bin/env python3
"""Coset test: pinned sieve restricted to n = 1 mod 4 (and 3 mod 4), lags h = 0 mod 4 only.
The restricted pattern has no mirror symmetry about 0 (2m = 1 mod 4 impossible). Does the origin deficit survive?
Compare the origin window [1, x] with far translates, block weights; also the full odd pattern at h = 0 mod 4 for reference."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import tail_z
W = 4620
from sympy import primerange
j = int(sys.argv[1]); z = int(sys.argv[2]); nrep = int(sys.argv[3])
x = 1 << j; H = x // 2; hs = np.arange(4, H + 1, 4); odd_p = list(primerange(3, z + 1)); S = tail_z(hs, z)
BLK = 1 << 15
def sieve(y0):
    n = np.arange(y0 + 1, y0 + x + 1); s = (n & 1).astype(bool)
    for p in odd_p: s &= (n % p != 0)
    return s, n
def blockweight(s):
    cnt = s.reshape(-1, BLK).sum(1).astype(np.float64); dens = np.maximum(cnt, 1) / BLK
    centres = (np.arange(len(cnt)) + 0.5) * BLK
    return np.where(s, 1.0 / np.interp(np.arange(len(s)) + 0.5, centres, dens), 0.0)
def energy(f, y0):
    N = 1
    while N < 2 * x: N <<= 1
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[:H + 1]
    F2 = np.fft.rfft(f ** 2, N); D = np.fft.irfft(F2 * np.conj(F2), N)[:H + 1]
    n = np.arange(y0 + 1, y0 + x + 1); Na = np.bincount(n % W, weights=f, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    main = Cw[hs % W] * (W / x) * (1 - hs / x) * S
    E = R[hs] - main; return float(np.sum(E ** 2) / np.sum(D[hs]))
rng = np.random.default_rng(13)
ys = [0] + [int(rng.integers(1 << 28, 1 << 30)) for _ in range(nrep)]
out = {k: [] for k in ('odd', 'c1', 'c3')}
for y0 in ys:
    s, n = sieve(y0); w = blockweight(s)
    out['odd'].append(energy(w, y0))
    out['c1'].append(energy(np.where(n % 4 == 1, w, 0.0), y0))
    out['c3'].append(energy(np.where(n % 4 == 3, w, 0.0), y0))
print(f"x=2^{j} z={z}, h = 0 mod 4 only; origin vs {nrep} far translates (mean +- se): ")
for k, name in (('odd', 'all odd survivors'), ('c1', 'coset 1 mod 4'), ('c3', 'coset 3 mod 4')):
    v = np.array(out[k]); far = v[1:]
    print(f"  {name:20s} origin {v[0]:.5f}  far {far.mean():.5f} +- {far.std(ddof=1)/math.sqrt(nrep):.5f}  d = {100*(v[0]/far.mean()-1):+.1f} %")
