#!/usr/bin/env python3
"""Big toy, per-lag normalised view: r(h) = E_pinned(h)^2 / mean_translates E(h)^2, averaged over h (and in quarters of h).
Also the window centred at 0 (symmetric block weights). usage: rough29.py j z nrep"""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import tail_z, W
from sympy import primerange
j = int(sys.argv[1]); z = int(sys.argv[2]); nrep = int(sys.argv[3])
x = 1 << j; H = x // 2; hs = np.arange(1, H + 1); odd_p = list(primerange(3, z + 1)); S = tail_z(hs, z); BLK = 1 << 15
def sieve(y0, L=x):
    n = np.arange(y0 + 1, y0 + L + 1); s = (n & 1).astype(bool)
    for p in odd_p: s &= (n % p != 0)
    return s
def blockweight(s):
    cnt = s.reshape(-1, BLK).sum(1).astype(np.float64); dens = np.maximum(cnt, 1) / BLK
    centres = (np.arange(len(cnt)) + 0.5) * BLK
    return np.where(s, 1.0 / np.interp(np.arange(len(s)) + 0.5, centres, dens), 0.0)
def Evec(f, y0, L):
    N = 1
    while N < 2 * L: N <<= 1
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[:H + 1]
    n = np.arange(y0 + 1, y0 + L + 1); Na = np.bincount(n % W, weights=f, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    return R[hs] - Cw[hs % W] * (W / L) * (1 - hs / L) * S
rng = np.random.default_rng(5)
w = blockweight(sieve(0)); Ep = Evec(w, 0, x)
# centred window [-x/2, x/2): symmetric weights from the ray's weights
wc = np.zeros(x); wc[x // 2 + 1:] = w[:x // 2 - 1]; wc[:x // 2] = w[:x // 2][::-1]
Ec = Evec(wc, -x // 2 - 1, x)
Ef = np.array([Evec(blockweight(sieve(y0)), y0, x) for y0 in rng.integers(1 << 28, 1 << 30, nrep)])
m2 = (Ef ** 2).mean(0)
def rep(E, name):
    r = E ** 2 / m2
    print(f"  {name:28s}: mean_h r = {r.mean():.3f}; quarters of h: " + ' '.join(f"{r[i*H//4:(i+1)*H//4].mean():.3f}" for i in range(4)) + f"; sum E^2 / sum mean = {np.sum(E**2)/np.sum(m2):.3f}")
print(f"x=2^{j} z={z}, {nrep} translates; r(h) = E(h)^2 / mean_translates E(h)^2")
rep(Ep, 'ray [1, x]'); rep(Ec, 'centred [-x/2, x/2)'); rep(Ef[0], 'one translate (control)')
