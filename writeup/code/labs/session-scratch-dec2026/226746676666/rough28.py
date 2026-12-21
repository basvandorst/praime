#!/usr/bin/env python3
"""Streaming per-lag view: w_m(h) = Re(V_m(h) e(-m(X-1)/2Q)) real; for centres c in a list accumulate A_c(h) = sum_{m>0} w_m cos(2 pi m c/Q)
and S(h) = sum_m w_m^2; report mean_h (2 A_c / rms_h)^2 with rms_h^2 = 2 S(h), at checkpoints. usage: rough28.py z X mmax"""
import numpy as np, sys, math
from sympy import primerange
z = int(sys.argv[1]); X = int(sys.argv[2]); MM = int(sys.argv[3]); H = X // 2
odd_p = list(primerange(3, z + 1)); P = 1
for p in odd_p: P *= p
Q = 2 * P
n = np.arange(Q); s = (n & 1).astype(np.float64)
for p in odd_p: s[n % p == 0] = 0.0
sh = np.fft.fft(s) / Q; hs = np.arange(1, H + 1); L = (X - hs).astype(np.float64); shr = sh[::-1]
cs = {'c=0 (centred)': 0.0, 'c=X/8': X / 8, 'c=X/4': X / 4, 'c=3X/8': 3 * X / 8, 'c=X/2 (ray)': (X + 1) / 2, 'c=3X/4': 3 * X / 4, 'c=X': float(X), 'c=2X': 2.0 * X, 'c=4X': 4.0 * X, 'c=8X': 8.0 * X, 'c=16X': 16.0 * X}
A = {k: np.zeros(H) for k in cs}; S = np.zeros(H); maximag = 0.0
checks = [c for c in (640, 1280, 2560, 5120, 10240, 20480) if c <= MM]
print(f"z={z} X={X} Q={Q} u={math.log(X)/math.log(z):.2f}; per-lag normalised energy mean_h (E_c(h)/rms_h)^2:", flush=True)
for m in range(1, MM + 1):
    w = np.exp(2j * np.pi * (m / Q)); Gm = (np.exp(2j * np.pi * (m / Q) * L) - 1) / (w - 1)
    Tm = (np.fft.ifft(np.roll(shr, m + 1) * sh) * Q)[1:H + 1]
    Vm = Gm * Tm; wm_c = Vm * np.exp(-2j * np.pi * m * (X - 1) / (2 * Q)); wm = np.real(wm_c)
    maximag = max(maximag, float(np.max(np.abs(np.imag(wm_c)))))
    S += wm ** 2
    for k, c in cs.items(): A[k] += wm * math.cos(2 * math.pi * m * c / Q)
    if m in checks:
        rms2 = 2 * S
        print(f"  |m|<={m:5d} (||phi||X<={m*X/Q:.0f}; max imag {maximag:.1e}): " + ' '.join(f"{k}: {np.mean((4*A[k]**2/np.maximum(rms2,1e-300))[1::2]):.3f}" for k in cs), flush=True)
