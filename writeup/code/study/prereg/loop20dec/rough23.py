#!/usr/bin/env python3
"""Pinned-sieve origin deficit in units of D (the Poisson scale), like the primes' epsilon.
Delta_D = 100 (e_far - e_pinned)  [% of D], with e = sum E^2 / sum D, block weights, W = 2310, h <= x/2.
usage: rough12.py j z nrep"""
import numpy as np, sys, math
sys.path.insert(0, '.')
Wopt = int(sys.argv[4]); W = Wopt
from sympy import primerange as _pr, factorint as _fi
def tail_z(hs, z):
    logS = np.zeros(len(hs)); p0 = max(_fi(Wopt)) + 1
    for p in _pr(p0, z + 1):
        div = (hs % p == 0)
        logS += np.where(div, -math.log(1 - 1 / p), math.log((1 - 2 / p) / (1 - 1 / p) ** 2))
    return np.exp(logS)
from sympy import primerange
j = int(sys.argv[1]); z = int(sys.argv[2]); nrep = int(sys.argv[3])
x = 1 << j; H = x // 2; hs = np.arange(1, H + 1); odd_p = list(primerange(3, z + 1)); S = tail_z(hs, z)
BLK = 1 << 15
def sieve(y0):
    n = np.arange(y0 + 1, y0 + x + 1); s = (n & 1).astype(bool)
    for p in odd_p: s &= (n % p != 0)
    return s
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
    E = R[hs] - Cw[hs % W] * (W / x) * (1 - hs / x) * S
    return float(np.sum(E ** 2) / np.sum(D[hs]))
rng = np.random.default_rng(j * 1000 + z)
e0 = energy(blockweight(sieve(0)), 0)
far = np.array([energy(blockweight(sieve(y0)), y0) for y0 in rng.integers(1 << 28, 1 << 30, nrep)])
u = j * math.log(2) / math.log(z)
print(f"W={W} x=2^{j} z={z} u={u:.2f}: pinned e={e0:.5f}, far {far.mean():.5f} (sd1 {far.std(ddof=1):.5f}, se {far.std(ddof=1)/math.sqrt(nrep):.5f}); "
      f"Delta_D = {100*(far.mean()-e0):+.2f} +- {100*far.std(ddof=1)/math.sqrt(nrep):.2f} % of D  (relative {100*(e0/far.mean()-1):+.1f} %; pinned is {(far.mean()-e0)/far.std(ddof=1):.1f} sd1 below)")
