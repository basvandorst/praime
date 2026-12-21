#!/usr/bin/env python3
"""Origin deficit, loop 1: z-rough numbers (deterministic sieve, constant weight).
Window [y+1, y+x], odd n only, sieve by odd primes <= z. E(h) = R(h) - rho^2 S_z(h) (x-h)/2.
Energy e(y) = sum_{h even <= H} E(h)^2. Compare origin y=0, small shifts y = x/8..4x, far translates."""
import numpy as np, sys, math
from sympy import primerange

x = int(sys.argv[1]) if len(sys.argv) > 1 else 1 << 16
z = int(sys.argv[2]) if len(sys.argv) > 2 else int(x ** 0.5)
H = x // 2
odd_primes = [p for p in primerange(3, z + 1)]
rho = 1.0
for p in odd_primes:
    rho *= 1 - 1 / p
hs = np.arange(2, H + 1, 2)
# truncated singular series for even h: prod_{p<=z, p odd} (1 - nu_p(h)/p)/(1-1/p)^2, nu = 1 if p|h else 2
logS = np.zeros(len(hs))
for p in odd_primes:
    div = (hs % p == 0)
    logS += np.where(div, math.log((1 - 1 / p) / (1 - 1 / p) ** 2), math.log((1 - 2 / p) / (1 - 1 / p) ** 2))
S = np.exp(logS)

def sieve_window(y):
    # indicator of odd n in [y+1, y+x] coprime to all odd primes <= z
    n = np.arange(y + 1, y + x + 1)
    s = (n & 1).astype(bool)
    for p in odd_primes:
        s &= (n % p != 0)
    return s.astype(np.float64)

def energy(y):
    s = sieve_window(y)
    N = len(s)
    # autocorrelation via FFT
    L = 1
    while L < 2 * N:
        L <<= 1
    F = np.fft.rfft(s, L)
    R = np.fft.irfft(F * np.conj(F), L)[:H + 1]
    Rh = R[hs]
    main = rho ** 2 * S * (x - hs) / 2.0
    E = Rh - main
    return float(np.sum(E ** 2)), float(np.sum(E)), s.sum()

rng = np.random.default_rng(1)
far = [energy(int(y))[0] for y in rng.integers(20 * x, 2000 * x, 40)]
far_mean, far_sd = np.mean(far), np.std(far) / math.sqrt(len(far))
print(f"x={x} z={z} |hs|={len(hs)} rho={rho:.5f}  far energy mean {far_mean:.4g} +- {far_sd:.2g} (rel sd of one window {np.std(far)/far_mean:.3f})")
for frac in [0, 1/64, 1/16, 1/8, 1/4, 1/2, 1, 2, 3, 4, 8]:
    y = int(frac * x)
    e, se, cnt = energy(y)
    print(f"y/x={frac:<6g} energy/far = {e/far_mean:.4f}   sumE={se:.1f} count={int(cnt)}")
# symmetric window about 0: [-x/2, x/2]
n = np.arange(-x // 2, x // 2 + 1)
s = (np.abs(n) & 1).astype(bool)
for p in odd_primes:
    s &= (n % p != 0)
s = s.astype(np.float64)
N = len(s); L = 1
while L < 2 * N: L <<= 1
F = np.fft.rfft(s, L); R = np.fft.irfft(F * np.conj(F), L)[:H + 1]
E = R[hs] - rho ** 2 * S * (N - hs) / 2.0
print(f"symmetric [-x/2,x/2]: energy/far = {np.sum(E**2)/far_mean:.4f}")
