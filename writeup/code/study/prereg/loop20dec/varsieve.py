#!/usr/bin/env python3
"""Empirical HL reference for the origin window: a random sieve of depth sqrt(n).
Odd n in [1, x_max] survives iff n != a_p (mod p) for every odd prime p with p^2 <= n (random class a_p per prime).
Weight w(n) = 1/rho(n), rho(n) = (1/2) prod_{3<=p<=sqrt n}(1-1/p): exact expected density, so mean weight 1 like Lambda.
Same pipeline as the primes (origin2.measure). Nested windows [1, 2^j], j = j0..j1; nreal realisations.
Prints the primes' e per j and the sieve mean +- se, and the ratio."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from origin2 import measure, singular_tail, lam_window
from sympy import primerange

j0, j1, nreal = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
xmax = 1 << j1
rng = np.random.default_rng(seed)
odd_p = list(primerange(3, int(math.isqrt(xmax)) + 1))
n = np.arange(1, xmax + 1)
# density rho(n): product over odd p with p^2 <= n
rho = np.full(xmax, 0.5)
acc = 0.5
bounds = []
prev = 1
for p in odd_p:
    # n in [prev, p^2 - 1] have density acc (before including p)
    rho[prev - 1:p * p - 1] = acc
    acc *= (1 - 1 / p)
    prev = p * p
rho[prev - 1:] = acc
tails = {}
for j in range(j0, j1 + 1):
    x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
    tails[j] = (hs, singular_tail(hs, max(int(math.sqrt(H)) + 1, 200)))
# primes
ep = []
for j in range(j0, j1 + 1):
    hs, S = tails[j]
    ep.append(measure(0, 1 << j, S, hs)[0])
ep = np.array(ep)
allE = []
for r in range(nreal):
    s = (n & 1).astype(bool)
    for p in odd_p:
        a = rng.integers(0, p)
        m = (n % p == a)
        m[:p * p - 1] = False  # p acts only on n >= p^2
        s &= ~m
    w = np.where(s, 1.0 / rho, 0.0)
    es = []
    for j in range(j0, j1 + 1):
        hs, S = tails[j]
        x = 1 << j
        # measure() needs a lam array for the window: emulate by calling the FFT part directly
        lam = w[:x]
        H = hs[-1]; L = 1
        while L < 2 * x: L <<= 1
        F = np.fft.rfft(lam, L); R = np.fft.irfft(F * np.conj(F), L)[:H + 1]
        F2 = np.fft.rfft(lam ** 2, L); R2 = np.fft.irfft(F2 * np.conj(F2), L)[:H + 1]
        W = 2310
        Na = np.bincount(np.arange(1, x + 1) % W, weights=lam, minlength=W)
        FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
        main = Cw[hs % W] * (W / x) * (1 - hs / x) * S
        E = R[hs] - main
        es.append(float(np.sum(E ** 2) / np.sum(R2[hs])))
    allE.append(es)
allE = np.array(allE)
print(f"depth-sqrt(n) random sieve, {nreal} realisations, nested origin windows; primes vs sieve")
print(" j    e_primes   e_sieve mean   se      sd1    primes/sieve  (primes-sieve)/sieve %")
for i, j in enumerate(range(j0, j1 + 1)):
    m = allE[:, i].mean(); se = allE[:, i].std(ddof=1) / math.sqrt(nreal); sd1 = allE[:, i].std(ddof=1)
    print(f"{j:2d}   {ep[i]:.5f}   {m:.5f}   {se:.5f}  {sd1:.5f}   {ep[i]/m:.4f}    {100*(ep[i]-m)/m:+.2f} +- {100*se/m:.2f}")
np.save(f'varsieve_{j0}_{j1}_{seed}.npy', allE)
