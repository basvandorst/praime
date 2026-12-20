#!/usr/bin/env python3
"""Common pipeline for the primes and the toy at u = 2.
In the window [1, x] with block weights (1/block density), W = 2310, h <= x/2:
  (a) primes (odd primes only), main term with the truncated singular series S_z, z = sqrt(x);
  (b) primes, main term with the full singular series S (tail to 10^6 via product; W part exact);
  (c) pinned z-rough numbers, S_z (= the toy);
  (d) far translates of the z-rough numbers, S_z (toy reference, nrep);
  (e) primes in far windows [y, y+x], S_full, with block weights (prime reference; off-diagonal scaling differs).
Prints e for each and the differences in % of D."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import tail_z, W
from sympy import primerange
import gmpy2
j = int(sys.argv[1]); nrep = int(sys.argv[2])
x = 1 << j; H = x // 2; hs = np.arange(1, H + 1); z = int(round(math.sqrt(x)))
odd_p = list(primerange(3, z + 1)); Sz = tail_z(hs, z); Sfull = tail_z(hs, 1 << 20)
BLK = 1 << 15
def sieve(y0):
    n = np.arange(y0 + 1, y0 + x + 1); s = (n & 1).astype(bool)
    for p in odd_p: s &= (n % p != 0)
    return s
def primes_in(y0):
    # odd primes in (y0, y0+x] by segmented sieve
    n = np.arange(y0 + 1, y0 + x + 1); s = (n & 1).astype(bool)
    for p in primerange(3, int(math.isqrt(y0 + x)) + 1):
        start = (-(y0 + 1)) % p; s[start::p] = False
        if y0 + 1 <= p <= y0 + x: s[p - y0 - 1] = True
    if y0 == 0: s[0] = False  # n = 1
    return s
def blockweight(s):
    cnt = s.reshape(-1, BLK).sum(1).astype(np.float64); dens = np.maximum(cnt, 1) / BLK
    centres = (np.arange(len(cnt)) + 0.5) * BLK
    return np.where(s, 1.0 / np.interp(np.arange(len(s)) + 0.5, centres, dens), 0.0)
def energy(f, y0, S):
    N = 1
    while N < 2 * x: N <<= 1
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[:H + 1]
    F2 = np.fft.rfft(f ** 2, N); D = np.fft.irfft(F2 * np.conj(F2), N)[:H + 1]
    n = np.arange(y0 + 1, y0 + x + 1); Na = np.bincount(n % W, weights=f, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    E = R[hs] - Cw[hs % W] * (W / x) * (1 - hs / x) * S
    return float(np.sum(E ** 2) / np.sum(D[hs]))
rng = np.random.default_rng(99)
wp = blockweight(primes_in(0)); wt = blockweight(sieve(0))
ea = energy(wp, 0, Sz); eb = energy(wp, 0, Sfull); ec = energy(wt, 0, Sz)
ys = rng.integers(1 << 28, 1 << 30, nrep)
ed = np.array([energy(blockweight(sieve(y)), y, Sz) for y in ys])
ee = np.array([energy(blockweight(primes_in(y)), y, Sfull) for y in ys])
print(f"x=2^{j} z={z}: (a) primes/S_z {ea:.5f}  (b) primes/S_full {eb:.5f}  (c) pinned toy {ec:.5f}  (d) toy far {ed.mean():.5f} +- {ed.std(ddof=1)/math.sqrt(nrep):.5f}  (e) primes far/S_full {ee.mean():.5f} +- {ee.std(ddof=1)/math.sqrt(nrep):.5f}")
print(f"  primes/S_z - pinned toy = {100*(ea-ec):+.2f} % D (same set up to primes <= z);  primes/S_full - primes/S_z = {100*(eb-ea):+.2f} % D (reference shift)")
print(f"  toy deficit (d)-(c) = {100*(ed.mean()-ec):+.2f} % D;  primes vs toy far: (d)-(a) = {100*(ed.mean()-ea):+.2f} % D;  primes far - primes origin (S_full): (e)-(b) = {100*(ee.mean()-eb):+.2f} % D")
