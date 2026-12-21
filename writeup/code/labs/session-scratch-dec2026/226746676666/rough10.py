#!/usr/bin/env python3
"""Mirror identity test for the pinned sieve. With w(-n) = w(n) (even pattern, symmetric weights) and g_h(n) = w(n)w(n+h) - mean:
   sum_{n in [-x, x-1]} g_h(n) = 2 * sum_{n in [1, x-h]} g_h(n) + sum_{n in [-h, 0]} g_h(n)
   i.e. E_long = 2 E_ray + E_strad  exactly for the counts (main terms nearly additive).
Hypothesis H: the centred interval [-x, x-1] is generic: Q_long_c = sum E_long^2 ~ Q_gen(2x) (far translates of length 2x).
Then Q_ray = (1/4) sum (E_long - E_strad)^2 and the ray deficit is Q_ray / Q_gen(x) ~ (1/4) Q_gen(2x)/Q_gen(x) + straddle terms."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import tail_z, W
from sympy import primerange
j = int(sys.argv[1]); z = int(sys.argv[2]); nrep = int(sys.argv[3])
x = 1 << j; H = x // 2; hs = np.arange(1, H + 1); odd_p = list(primerange(3, z + 1))
S = tail_z(hs, z) if 'tail_z' in dir() else None
BLK = 1 << 15
def sieve(y0, L):
    n = np.arange(y0 + 1, y0 + L + 1); s = (n & 1).astype(bool)
    for p in odd_p: s &= (n % p != 0)
    return s
def blockweight(s):
    cnt = s.reshape(-1, BLK).sum(1).astype(np.float64); dens = np.maximum(cnt, 1) / BLK
    centres = (np.arange(len(cnt)) + 0.5) * BLK
    return np.where(s, 1.0 / np.interp(np.arange(len(s)) + 0.5, centres, dens), 0.0)
def parts(f, y0, L):
    """R(h), main(h), D(h) for the weights f on [y0+1, y0+L]"""
    N = 1
    while N < 2 * L: N <<= 1
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[:H + 1]
    F2 = np.fft.rfft(f ** 2, N); D = np.fft.irfft(F2 * np.conj(F2), N)[:H + 1]
    n = np.arange(y0 + 1, y0 + L + 1); Na = np.bincount(n % W, weights=f, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    main = Cw[hs % W] * (W / L) * (1 - hs / L) * S
    return R[hs], main, D[hs]
rng = np.random.default_rng(11)
# ray
s = sieve(0, x); w = blockweight(s)
R_ray, M_ray, D_ray = parts(w, 0, x); E_ray = R_ray - M_ray
# centred, symmetric weights: n in [-x, x-1]; index i = n + x; w_c[i] = w[|n|-1] for n != 0
wc = np.zeros(2 * x); wc[x + 1:] = w[:x - 1]; wc[:x] = w[::-1]
R_long, M_long, D_long = parts(wc, -x - 1, 2 * x); E_long = R_long - M_long
# straddle: sum_{m=1}^{h-1} w(m) w(h-m) (autoconvolution), main = M_long - 2 M_ray
N = 1
while N < 2 * x: N <<= 1
F = np.fft.rfft(w, N); conv = np.fft.irfft(F * F, N)  # conv[k] = sum_{i+j=k} w[i]w[j], w[i] = w(i+1): sum w(m)w(h-m) = conv[h-2]
R_strad = conv[hs - 2]; M_strad = M_long - 2 * M_ray; E_strad = R_strad - M_strad
print(f"x=2^{j} z={z}: count identity R_long - 2R_ray - R_strad: max |.| = {np.max(np.abs(R_long - 2 * R_ray - R_strad)):.3e}")
Q_ray = np.sum(E_ray ** 2); Q_long = np.sum(E_long ** 2); Q_strad = np.sum(E_strad ** 2); X_ls = np.sum(E_long * E_strad)
print(f"Q_ray = {Q_ray:.6g}; (1/4) sum (E_long - E_strad)^2 = {0.25 * np.sum((E_long - E_strad) ** 2):.6g}")
print(f"Q_long(centred) = {Q_long:.6g}, Q_strad = {Q_strad:.6g}, cross sum E_long E_strad = {X_ls:.6g}")
# generic references
Qg = {x: [], 2 * x: []}
for L in (x, 2 * x):
    for r in range(nrep):
        y0 = int(rng.integers(1 << 28, 1 << 30)); sg = sieve(y0, L); Rg, Mg, Dg = parts(blockweight(sg), y0, L)
        Qg[L].append(np.sum((Rg - Mg) ** 2))
for L in (x, 2 * x):
    v = np.array(Qg[L]); print(f"Q_gen(L={L}) = {v.mean():.6g} +- {v.std(ddof=1)/math.sqrt(nrep):.6g}")
g1, g2 = np.mean(Qg[x]), np.mean(Qg[2 * x])
print(f"ray deficit Q_ray/Q_gen(x) = {Q_ray/g1:.4f}")
print(f"H test: Q_long(centred)/Q_gen(2x) = {Q_long/g2:.4f}")
print(f"growth Q_gen(2x)/Q_gen(x) = {g2/g1:.4f} = 2^alpha, alpha = {math.log2(g2/g1):.3f}; prediction (1/4) 2^alpha = {g2/g1/4:.4f}")
print(f"with straddle: (1/4)(Q_long + Q_strad - 2 cross)/Q_gen(x) using generic Q_long: {(g2 + Q_strad - 2 * X_ls)/(4*g1):.4f}")
# straddle vs generic short intervals: compare Q_strad to generic energy of intervals of length h? report E_strad^2 binned
nb = 8; edges = np.linspace(0, H, nb + 1)
print("h-bin: mean E_ray^2, mean E_strad^2, mean E_long^2, mean E_long*E_strad")
for b in range(nb):
    m = (hs > edges[b]) & (hs <= edges[b + 1])
    print(f"  {int(edges[b]):>7d}-{int(edges[b+1]):<7d} {np.mean(E_ray[m]**2):10.4g} {np.mean(E_strad[m]**2):10.4g} {np.mean(E_long[m]**2):10.4g} {np.mean(E_long[m]*E_strad[m]):10.4g}")
