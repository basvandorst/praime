#!/usr/bin/env python3
"""Streaming version of rough25: y=0 energy from |m| <= mmax is sum_h |sum_m e(m(y+1)/Q) V_m(h)|^2 (no matrix);
diagonal = sum_m sum_h |V_m|^2; mirror = 2 Re sum_{m>0} e(2m/Q) sum_h V_m(h)^2. Checkpoints in mmax. usage: rough27.py z X mmax"""
import numpy as np, sys, math
from sympy import primerange
z = int(sys.argv[1]); X = int(sys.argv[2]); MM = int(sys.argv[3]); H = X // 2
odd_p = list(primerange(3, z + 1)); P = 1
for p in odd_p: P *= p
Q = 2 * P
n = np.arange(Q); s = (n & 1).astype(np.float64)
for p in odd_p: s[n % p == 0] = 0.0
sh = np.fft.fft(s) / Q; hs = np.arange(1, H + 1)
C = np.real(np.fft.ifft(np.abs(np.fft.fft(s)) ** 2))[:H + 1] / Q
s2 = np.concatenate([s, s[:X + 1]]); N = 1
while N < 2 * X: N <<= 1
def energy_direct(y):
    f = s2[y + 1:y + X + 1]; F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[1:H + 1]
    return float(np.sum((R - C[1:] * (X - hs)) ** 2))
E0 = energy_direct(0); step = max(1, Q // 6000); ys = np.arange(0, Q, step)
Ey = np.array([energy_direct(int(y)) for y in ys]); mean_all = Ey.mean(); Delta = E0 - mean_all
print(f"z={z} X={X} Q={Q} u={math.log(X)/math.log(z):.2f}: E0 {E0:.6g}, mean {mean_all:.6g}, Delta {Delta:+.6g} ({100*Delta/mean_all:+.2f} %)", flush=True)
L = (X - hs).astype(np.float64); shr = sh[::-1]
A = np.zeros(H, complex); diag = 0.0; mirror = 0.0
checks = [c for c in (160, 320, 640, 1280, 2560, 5120, 10240, 20480) if c <= MM]
print("mmax  ||phi||X  diag/mean  y0total/E0  offdiag/Delta  mirror/Delta", flush=True)
for m in range(1, MM + 1):
    w = np.exp(2j * np.pi * (m / Q)); Gm = (np.exp(2j * np.pi * (m / Q) * L) - 1) / (w - 1)
    Tm = (np.fft.ifft(np.roll(shr, m + 1) * sh) * Q)[1:H + 1]
    Vm = Gm * Tm; ph = np.exp(2j * np.pi * m / Q)
    A += ph * Vm + np.conj(ph) * np.conj(Vm)          # m and -m (V_{-m} = conj V_m)
    diag += 2 * np.sum(np.abs(Vm) ** 2)
    mirror += 2 * np.real(np.exp(2j * np.pi * 2 * m / Q) * np.sum(Vm ** 2))
    if m in checks:
        tot = float(np.sum(np.abs(A) ** 2))
        print(f"{m:5d}  {m*X/Q:7.1f}  {diag/mean_all:8.4f}  {tot/E0:9.4f}  {(tot-diag)/Delta:9.4f}  {mirror/Delta:9.4f}", flush=True)
