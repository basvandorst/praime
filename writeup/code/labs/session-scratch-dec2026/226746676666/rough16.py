#!/usr/bin/env python3
"""Exhaustive small toy: pinned pattern s(n) = [n odd, (n, P_z) = 1], period P2 = 2 prod p; windows [y+1, y+x] for every y mod P2.
Exact periodic main term C(h) (x - h) with per-window density normalisation. e(y) = sum_h E_y(h)^2 / sum_h D_y(h), h <= x/2.
Reports e(0) vs the distribution over y, the profile near y = 0, and the dependence on which primes divide y."""
import numpy as np, sys, math
from sympy import primerange
z = int(sys.argv[1]); x = int(sys.argv[2]); step = 1; ALLPAR = len(sys.argv) > 3
odd_p = list(primerange(3, z + 1)); P = 1
for p in odd_p: P *= p
P2 = 2 * P
n = np.arange(P2 + x + 1); s = np.ones(len(n)) if ALLPAR else (n & 1).astype(np.float64)
for p in odd_p: s[n % p == 0] = 0.0
per = s[:P2]; dens = per.mean()
H = x // 2; hs = np.arange(1, H + 1)
# exact periodic autocorrelation C(h) = (1/P2) sum_n s(n) s(n+h)
Fp = np.fft.rfft(per); C = np.fft.irfft(Fp * np.conj(Fp), P2)[:H + 1] / P2
N = 1
while N < 2 * x: N <<= 1
ys = np.arange(0, P2, step)
e = np.empty(len(ys))
for i, y in enumerate(ys):
    w = s[y + 1:y + x + 1]; cnt = w.sum(); f = w * (x / cnt)   # density-normalised weights (mean weight*density = 1)
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[1:H + 1]
    F2 = np.fft.rfft(f * f, N); D = np.fft.irfft(F2 * np.conj(F2), N)[1:H + 1]
    main = C[1:] / dens ** 2 * (x - hs)   # pairs expected with weight 1/dens each
    E = R - main; e[i] = np.sum(E ** 2) / np.sum(D)
m, sd = e.mean(), e.std()
print(f"z={z} x={x} u={math.log(x)/math.log(z):.2f} P2={P2} density {dens:.4f}; windows {len(ys)} (step {step})")
print(f"e(0) = {e[0]:.5f}; mean over y {m:.5f}, sd {sd:.5f}; e(0)/mean = {e[0]/m:.4f}; rank of y=0: {np.sum(e < e[0])/len(e):.4f} quantile")
prof = [0, x // 8, x // 4, x // 2, x, 2 * x, 4 * x, 8 * x, 16 * x]
print("profile e(y)/mean at y = 0, x/8, x/4, x/2, x, 2x, 4x, 8x, 16x: " + ' '.join(f"{e[(q % P2) // step]/m:.3f}" for q in prof))
spec = {'centred at 0 (y=-x/2)': -x // 2, 'start at P (y=P)': P, 'centred at P': P - x // 2, 'centred at P/2': P // 2 - x // 2, 'centred at 3P/2': 3 * P // 2 - x // 2, 'start at P/2': P // 2, 'centred at P/4': P // 4 - x // 2}
print("special windows: " + '; '.join(f"{k}: {e[(v % P2)//step]/m:.3f}" for k, v in spec.items()))
hi = np.argsort(e)[-6:]
print("6 highest-energy y: " + ', '.join(f"{ys[i]}:{e[i]/m:.3f}" for i in hi))
print("mirror check e(y) = e(-y-x): " + ' '.join(f"{e[(q//step)]/e[((-q - x) % P2)//step]:.4f}" for q in (0, x//4, x, 3*x) if step == 1))
print("alignment: mean e(y)/mean over y with p | y, and with p | (y + x/2)... per prime:")
yy = ys
for p in odd_p:
    a = e[yy % p == 0].mean() / m; b = e[(yy + x // 2) % p == 0].mean() / m
    print(f"  p={p:3d}: p|y {a:.4f}   p|(y+x/2) {b:.4f}   (fraction {1/p:.3f})")
k = np.zeros(len(yy), int)
for p in odd_p: k += (yy % p == 0)
print("by number of primes dividing y: " + ' '.join(f"k={kk}: {e[k == kk].mean()/m:.4f} (n={np.sum(k==kk)})" for kk in range(k.max() + 1)))
# lowest-energy windows
idx = np.argsort(e)[:10]
print("10 lowest-energy y (mod P2) and gcd(y, P), gcd(y + x/2, P): " + ', '.join(f"{ys[i]}:{e[i]/m:.3f}/g{math.gcd(int(ys[i]), P)}/c{math.gcd(int(ys[i]) + x // 2, P)}" for i in idx))
