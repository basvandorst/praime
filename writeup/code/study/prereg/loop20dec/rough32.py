#!/usr/bin/env python3
"""Primes: deficit of the origin window by quartile of the singular series S(h) (deterministic bins, even lags, band x/8 < h <= x/4).
Lambda-type weights (log n), W-conditioned main term with full tail, projection of K smooth modes removed (as rough22, K=2);
E^2 of the pinned window against the mean over far translates [2^28, 2^30]. usage: rough32.py j nrep"""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import W
from sympy import primerange
j = int(sys.argv[1]); nrep = int(sys.argv[2]); K = int(sys.argv[3]) if len(sys.argv) > 3 else 2
x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
# full singular series for p >= 3 (no W conditioning in the ranking) up to sqrt(2^30 + x)
logS = np.zeros(H)
for p in primerange(3, 1 << 15):
    if p > 1000: break
    logS += np.where(hs % p == 0, -np.log(1 - 1 / p), np.log((1 - 2 / p) / (1 - 1 / p) ** 2))
Sfull = np.exp(logS)
def tail(z):
    t = np.ones(H)
    for p in primerange(13, z + 1):
        t *= np.where(hs % p == 0, 1 / (1 - 1 / p), (1 - 2 / p) / (1 - 1 / p) ** 2)
    return t
def primes_in(y0):
    n = np.arange(y0 + 1, y0 + x + 1); s = (n & 1).astype(bool)
    for p in primerange(3, int(math.isqrt(y0 + x)) + 1):
        start = (-(y0 + 1)) % p; s[start::p] = False
        if y0 + 1 <= p <= y0 + x: s[p - y0 - 1] = True
    if y0 == 0: s[0] = False
    return s
def Evec(y0):
    s = primes_in(y0); n = np.arange(y0 + 1, y0 + x + 1); f = np.where(s, np.log(np.maximum(n, 2)), 0.0)
    S = tail(int(math.isqrt(y0 + x)))
    N = 1
    while N < 2 * x: N <<= 1
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[:H + 1]
    Na = np.bincount(n % W, weights=f, minlength=W); FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    main = Cw[hs % W] * (W / x) * (1 - hs / x) * S; E = R[hs] - main
    t = hs / x; base = main / (1 - t); B = np.stack([base * t ** k for k in range(K + 1)], axis=1)
    beta, *_ = np.linalg.lstsq(B, E, rcond=None)
    F2 = np.fft.rfft(f ** 2, N); D = np.fft.irfft(F2 * np.conj(F2), N)[:H + 1][hs]
    return (E - B @ beta) / np.sqrt(D)  # normalised per window by its own D(h), so E^2/D is scale-free
rng = np.random.default_rng(32)
Ep = Evec(0); far = [Evec(int(y)) for y in rng.integers(1 << 28, 1 << 30, nrep)]
m2 = np.mean([F ** 2 for F in far[:-2]], axis=0); fresh = far[-2:]
band = (hs % 2 == 0) & (hs > x // 8) & (hs <= x // 4)
qS = np.quantile(Sfull[band], [0.25, 0.5, 0.75])
qs = [band & (Sfull > lo) & (Sfull <= hi) for lo, hi in [(-np.inf, qS[0]), (qS[0], qS[1]), (qS[1], qS[2]), (qS[2], np.inf)]]
print("E normalised by sqrt(D(h)) of its own window")
print(f"primes, x=2^{j}, {nrep-2} translates for the mean, 2 fresh; band x/8<h<=x/4, even lags, quartiles of S(h): mean S", [f"{Sfull[m].mean():.2f}" for m in qs])
print("  all even lags in band: pinned/far =", f"{np.sum(Ep[band]**2)/np.sum(m2[band]):.3f}", " fresh:", ' '.join(f"{np.sum(F[band]**2)/np.sum(m2[band]):.3f}" for F in fresh))
print("  pinned  :", ' '.join(f"{np.sum(Ep[m]**2)/np.sum(m2[m]):.3f}" for m in qs))
print("  fresh x2:", ' | '.join(' '.join(f"{np.sum(F[m]**2)/np.sum(m2[m]):.3f}" for m in qs) for F in fresh))
# robustness: whole lag range and other bands; the per-window e = sum E^2/sum D in % (E already divided by sqrt D so e = mean of E^2 over lags, weighted equally)
for name, m in (('all even h', hs % 2 == 0), ('even h <= x/16', (hs % 2 == 0) & (hs <= x // 16)), ('even x/16<h<=x/8', (hs % 2 == 0) & (hs > x // 16) & (hs <= x // 8)), ('even x/4<h<=x/2', (hs % 2 == 0) & (hs > x // 4))):
    print(f"  {name:18s}: pinned/far {np.sum(Ep[m]**2)/np.sum(m2[m]):.3f}  fresh {np.sum(fresh[0][m]**2)/np.sum(m2[m]):.3f} {np.sum(fresh[1][m]**2)/np.sum(m2[m]):.3f}   e_pinned {100*np.mean(Ep[m]**2):.2f} % of D, e_far {100*np.mean(m2[m]):.2f} % of D")
