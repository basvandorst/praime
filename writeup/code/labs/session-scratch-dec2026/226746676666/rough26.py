#!/usr/bin/env python3
"""Mirror-frequency decomposition in a box: the z-rough pattern on the circle of length Q = 2Y, even about 0 (and about Y),
window [1, X] with X << Y. Same algebra as rough25 (period Q). Direct mean over all y on the circle = diagonal; also the
mean over 'far' windows y in [2X, Y-2X]. usage: rough26.py z X Y mmax"""
import numpy as np, sys, math
from sympy import primerange
z = int(sys.argv[1]); X = int(sys.argv[2]); Y = int(sys.argv[3]); Mmax = int(sys.argv[4]); H = X // 2
Q = 2 * Y
odd_p = list(primerange(3, z + 1))
i = np.arange(Y); s_half = (i & 1).astype(np.float64)
for p in odd_p: s_half[i % p == 0] = 0.0          # s(n) for n = 0..Y-1 (s(0) = 0)
s = np.zeros(Q); s[:Y] = s_half; s[Y + 1:] = s_half[1:][::-1]   # s(Q - n) = s(n): even about 0; s(Y) := 0
sh = np.fft.fft(s) / Q
hs = np.arange(1, H + 1)
C = np.real(np.fft.ifft(np.abs(np.fft.fft(s)) ** 2))[:H + 1] / Q
s2 = np.concatenate([s, s[:X + 1]])
N = 1
while N < 2 * X: N <<= 1
def energy_direct(y):
    f = s2[y + 1:y + X + 1]
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[1:H + 1]
    E = R - C[1:] * (X - hs); return float(np.sum(E ** 2))
E0 = energy_direct(0)
step = max(1, Q // 8000); ys = np.arange(0, Q, step); Ey = np.array([energy_direct(int(y)) for y in ys])
mean_all = Ey.mean(); far = (ys >= 2 * X) & (ys <= Y - 2 * X); mean_far = Ey[far].mean()
Delta = E0 - mean_all
print(f"z={z} X={X} Y={Y} Q={Q} u={math.log(X)/math.log(z):.2f}: E0 {E0:.6g}; circle mean {mean_all:.6g} (sd {Ey.std():.3g}); far mean {mean_far:.6g} (sd {Ey[far].std():.3g}, n={far.sum()})")
print(f"  Delta vs circle mean {Delta:+.6g} ({100*Delta/mean_all:+.2f} %); vs far mean {E0-mean_far:+.6g} ({100*(E0-mean_far)/mean_far:+.2f} %)")
def G(L, phi):
    w = np.exp(2j * np.pi * phi); return (np.exp(2j * np.pi * phi * L) - 1) / (w - 1)
def T(m):
    a = np.roll(sh[::-1], m + 1) * sh; return (np.fft.ifft(a) * Q)[1:H + 1]
mp = np.arange(1, Mmax + 1); L = (X - hs).astype(np.float64)
V = np.zeros((Mmax, H), complex)
for k, m in enumerate(mp): V[k] = G(L, m / Q) * T(int(m))
# full off-diagonal within |m| <= Mmax, using V_{-m} = conj V_m: pairs (m1,m2) with signs
# energy at y: sum over all signed pairs. Build signed V: rows for +m and -m.
Vs = np.vstack([V, np.conj(V)]); msgn = np.concatenate([mp, -mp])
Mfull = Vs @ Vs.conj().T; ph = np.exp(2j * np.pi * (msgn[:, None] - msgn[None, :]) / Q)
Wm = np.real(Mfull * ph)
diag = np.trace(Wm); tot = np.sum(Wm); off = tot - diag
S2 = np.sum(V ** 2, axis=1)
mirror = 2 * np.real(np.sum(S2 * np.exp(2j * np.pi * 2 * mp / Q)))
print(f"  |m| <= {Mmax} (||phi|| X <= {Mmax*X/Q:.1f}): diag/circle mean {diag/mean_all:.3f}; y=0 total/E0 {tot/E0:.3f}; off-diagonal/Delta {off/Delta:.3f}; mirror pairs/Delta {mirror/Delta:.3f}")
for mm in (Mmax // 8, Mmax // 4, Mmax // 2):
    sel = np.abs(msgn) <= mm; Wsub = Wm[np.ix_(sel, sel)]
    sm = np.sum(S2[:mm] * np.exp(2j * np.pi * 2 * mp[:mm] / Q));
    print(f"  |m| <= {mm}: diag {np.trace(Wsub)/mean_all:.3f}, off/Delta {(np.sum(Wsub)-np.trace(Wsub))/Delta:.3f}, mirror/Delta {2*np.real(sm)/Delta:.3f}")
def mirror_at(y): return 2 * np.real(np.sum(S2 * np.exp(2j * np.pi * 2 * mp * (y + 1) / Q)))
print("  mirror term / Delta at y = 0, X/8, X/4, X/2, X, 2X, 4X, 8X: " + ' '.join(f"{mirror_at(y)/Delta:+.3f}" for y in (0, X//8, X//4, X//2, X, 2*X, 4*X, 8*X)))
print("  direct (E_y - circle mean)/Delta:            " + ' '.join(f"{(energy_direct(int(y))-mean_all)/Delta:+.3f}" for y in (0, X//8, X//4, X//2, X, 2*X, 4*X, 8*X)))
