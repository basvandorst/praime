#!/usr/bin/env python3
"""Density-gradient-free energy. Constant (or Lambda-type) weights, W-conditioned main term, then the projection of E(h) onto
the smooth modes {main(h) h^k / (1 - h/x), k = 0..K} is removed (least squares) before squaring. The same operation on the
pinned window and on the far translates. A density profile d0(1 + g(n)) changes the pair main term by S(h) times a smooth
function of h, which these modes absorb. usage: rough22.py j K nrep z1 z2 ..."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import tail_z, W
from sympy import primerange
j = int(sys.argv[1]); K = int(sys.argv[2]); nrep = int(sys.argv[3]); zs = [int(v) for v in sys.argv[4:]]
x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
def energy(f, y0, S):
    N = 1
    while N < 2 * x: N <<= 1
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[:H + 1]
    F2 = np.fft.rfft(f ** 2, N); D = np.fft.irfft(F2 * np.conj(F2), N)[:H + 1]
    n = np.arange(y0 + 1, y0 + x + 1); Na = np.bincount(n % W, weights=f, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    main = Cw[hs % W] * (W / x) * (1 - hs / x) * S
    E = R[hs] - main
    t = hs / x; base = main / (1 - t)
    B = np.stack([base * t ** k for k in range(K + 1)], axis=1)
    beta, *_ = np.linalg.lstsq(B, E, rcond=None); Er = E - B @ beta
    return float(np.sum(Er ** 2) / np.sum(D[hs])), float(np.sum(E ** 2) / np.sum(D[hs]))
def omega_table(umax, du=1e-3):
    us = np.arange(1.0, umax + du, du); om = np.zeros(len(us)); m = us <= 2; om[m] = 1 / us[m]; f = us * om
    for i in range(len(us)):
        if us[i] <= 2: continue
        k = int(round((us[i] - 2.0) / du)); k = min(max(k, 0), i - 1)
        f[i] = f[i - 1] + du * 0.5 * (om[k] + om[k - 1 if k > 0 else 0]); om[i] = f[i] / us[i]
    return us, om
def primes_in(y0):
    n = np.arange(y0 + 1, y0 + x + 1); s = (n & 1).astype(bool)
    for p in primerange(3, int(math.isqrt(y0 + x)) + 1):
        start = (-(y0 + 1)) % p; s[start::p] = False
        if y0 + 1 <= p <= y0 + x: s[p - y0 - 1] = True
    if y0 == 0: s[0] = False
    return s
print(f"x=2^{j}, K={K}, {nrep} translates; Delta = 100 (far - pinned) % of D, projected energies (raw in brackets)")
for z in zs:
    odd_p = list(primerange(3, z + 1)); S = tail_z(hs, z)
    def sieve(y0):
        n = np.arange(y0 + 1, y0 + x + 1); s = (n & 1).astype(bool)
        for p in odd_p: s &= (n % p != 0)
        return s
    rng = np.random.default_rng(j * 1000 + z)
    s0 = sieve(0); ec, ec_raw = energy(s0.astype(np.float64), 0, S)
    us, om = omega_table(max(2.5, j * math.log(2) / math.log(z)) + 0.1)
    uu = np.log(np.maximum(np.arange(1, x + 1), 3)) / math.log(z)
    eb, eb_raw = energy(np.where(s0, 1.0 / np.interp(np.clip(uu, 1.0, us[-1]), us, om), 0.0), 0, S)
    far = np.array([energy(sieve(y0).astype(np.float64), y0, S)[0] for y0 in rng.integers(1 << 28, 1 << 30, nrep)])
    fm, fse = far.mean(), far.std(ddof=1) / math.sqrt(nrep)
    line = (f"z={z:5d} u={j*math.log(2)/math.log(z):.2f}: far {fm:.5f}+-{fse:.5f} | pinned const {ec:.5f} [{ec_raw:.5f}] Delta {100*(fm-ec):+.2f} | "
            f"pinned Buchstab {eb:.5f} [{eb_raw:.5f}] Delta {100*(fm-eb):+.2f}")
    if abs(z * z - x) < 0.1 * x:
        pr = primes_in(0); ep, ep_raw = energy(pr.astype(np.float64), 0, S)
        el, el_raw = energy(np.where(pr, np.log(np.maximum(np.arange(1, x + 1), 2)), 0.0), 0, S)
        line += f" | primes const {ep:.5f} [{ep_raw:.5f}] Delta {100*(fm-ep):+.2f} | primes Lambda {el:.5f} [{el_raw:.5f}] Delta {100*(fm-el):+.2f}"
    print(line, flush=True)
