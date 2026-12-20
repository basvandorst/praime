#!/usr/bin/env python3
"""Same as rough12 but the pinned window gets Buchstab weights 1/omega(ln n / ln z) (exact asymptotic density, keeps the kink at z^2); translates keep block weights. Prints both pinned values.
Pinned-sieve origin deficit in units of D (the Poisson scale), like the primes' epsilon.
Delta_D = 100 (e_far - e_pinned)  [% of D], with e = sum E^2 / sum D, block weights, W = 2310, h <= x/2.
usage: rough12.py j z nrep"""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import tail_z, W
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
def omega_table(umax, du=1e-3):
    us = np.arange(1.0, umax + du, du); om = np.zeros(len(us)); m = us <= 2; om[m] = 1 / us[m]; f = us * om
    for i in range(len(us)):
        if us[i] <= 2: continue
        k = int(round((us[i] - 2.0) / du)); k = min(max(k, 0), i - 1)
        f[i] = f[i - 1] + du * 0.5 * (om[k] + om[k - 1 if k > 0 else 0]); om[i] = f[i] / us[i]
    return us, om
rng = np.random.default_rng(j * 1000 + z)
s0 = sieve(0); e0b = energy(blockweight(s0), 0)
us, om = omega_table(max(2.5, j * math.log(2) / math.log(z)) + 0.1)
uu = np.log(np.maximum(np.arange(1, x + 1), 3)) / math.log(z)
e0 = energy(np.where(s0, 1.0 / np.interp(np.clip(uu, 1.0, us[-1]), us, om), 0.0), 0)
far = np.array([energy(sieve(y0).astype(np.float64), y0) for y0 in rng.integers(1 << 28, 1 << 30, nrep)])
u = j * math.log(2) / math.log(z)
print(f"x=2^{j} z={z} u={u:.2f}: pinned(Buchstab) e={e0:.5f} [block {e0b:.5f}], far {far.mean():.5f} (sd1 {far.std(ddof=1):.5f}, se {far.std(ddof=1)/math.sqrt(nrep):.5f}); "
      f"Delta_D = {100*(far.mean()-e0):+.2f} +- {100*far.std(ddof=1)/math.sqrt(nrep):.2f} % of D  (relative {100*(e0/far.mean()-1):+.1f} %; pinned is {(far.mean()-e0)/far.std(ddof=1):.1f} sd1 below)")
