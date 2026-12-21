#!/usr/bin/env python3
"""Fourier decomposition of the origin deficit (8g) on the periodic toy.
s(n) = [n odd][(n, P) = 1], period Q = 2P. Window [y+1, y+X], lags 1..H, exact periodic main C(h)(X-h). Constant weights.
E_y(h) = sum_{m != 0} e(m(y+1)/Q) G_{X-h}(m/Q) T_m(h),  T_m(h) = sum_k s^(k) s^(m-k) e((m-k)h/Q),
sum_h E_y(h)^2 = sum_{m1,m2} e((m1-m2)(y+1)/Q) M(m1,m2),  M = V V^H with V_m(h) = G_{X-h}(m/Q) T_m(h).
Mean over y keeps m1 = m2; the deficit at y = 0 is the off-diagonal sum. Test: how much of Delta_direct is carried by |m| <= mmax.
usage: rough25.py z X"""
import numpy as np, sys, math
from sympy import primerange
z = int(sys.argv[1]); X = int(sys.argv[2]); H = X // 2; MM = int(sys.argv[3]) if len(sys.argv) > 3 else 640
odd_p = list(primerange(3, z + 1)); P = 1
for p in odd_p: P *= p
Q = 2 * P
n = np.arange(Q); s = (n & 1).astype(np.float64)
for p in odd_p: s[n % p == 0] = 0.0
sh = np.fft.fft(s) / Q                      # s^(k), s(n) = sum_k s^(k) e(kn/Q)
hs = np.arange(1, H + 1)
C = np.real(np.fft.ifft(np.abs(np.fft.fft(s)) ** 2))[:H + 1] / Q   # exact periodic autocorrelation
# ---- direct: energies for all y (periodic extension)
s2 = np.concatenate([s, s[:X + 1]])
N = 1
while N < 2 * X: N <<= 1
def energy_direct(y):
    f = s2[y + 1:y + X + 1]
    F = np.fft.rfft(f, N); R = np.fft.irfft(F * np.conj(F), N)[1:H + 1]
    E = R - C[1:] * (X - hs); return float(np.sum(E ** 2))
E0 = energy_direct(0)
step = max(1, Q // 6000)
ys = np.arange(0, Q, step); Ey = np.array([energy_direct(int(y)) for y in ys])
mean_all = Ey.mean(); Delta_direct = E0 - mean_all
print(f"z={z} X={X} Q={Q}: direct energy at y=0: {E0:.6g}; mean over y ({len(ys)} windows): {mean_all:.6g} (sd {Ey.std():.3g}); Delta_direct = {Delta_direct:+.6g} ({100*Delta_direct/mean_all:+.2f} %)")
# ---- Fourier: V_m(h) for |m| <= mmax
def G(L, phi):   # sum_{j=0}^{L-1} e(phi j), vectorised over L (array) at fixed phi
    if phi == 0: return L.astype(complex)
    w = np.exp(2j * np.pi * phi)
    return (np.exp(2j * np.pi * phi * L) - 1) / (w - 1)
def T(m):
    # T_m(h) = sum_k s^(k) s^(m-k) e((m-k) h/Q) = sum_j s^(m-j) s^(j) e(j h /Q) with j = m-k: inverse DFT of a_j = s^(m-j) s^(j)
    a = np.roll(sh[::-1], m + 1) * sh     # a_j = s^(m-j) s^(j): sh[::-1][i] = sh[-i mod Q] -> rolled by m+1 gives sh[(m-j) mod Q]
    t = np.fft.ifft(a) * Q                # sum_j a_j e(jh/Q)
    return t[1:H + 1]
# sanity: a_j construction
mtest = 7; jtest = 11; assert abs((np.roll(sh[::-1], mtest + 1) * sh)[jtest] - sh[(mtest - jtest) % Q] * sh[jtest]) < 1e-12
mmaxs = [m for m in (5, 10, 20, 40, 80, 160, 320, 640, 1280, 2560) if m <= MM]
Mmax = mmaxs[-1]
ms = np.array([m for m in range(-Mmax, Mmax + 1) if m != 0])
L = (X - hs).astype(np.float64)
V = np.zeros((len(ms), H), complex)
for i, m in enumerate(ms):
    V[i] = G(L, m / Q) * T(m)
Mfull = V @ V.conj().T
ph = np.exp(2j * np.pi * (ms[:, None] - ms[None, :]) / Q)   # e((m1-m2)(y+1)/Q) at y = 0
print("mmax  diag sum / mean_all   off-diagonal sum / Delta_direct   (y=0 energy from |m|<=mmax) / E0")
for mm in mmaxs:
    sel = np.abs(ms) <= mm
    Msub = Mfull[np.ix_(sel, sel)]; phsub = ph[np.ix_(sel, sel)]
    diag = np.real(np.trace(Msub)); tot = np.real(np.sum(Msub * phsub)); off = tot - diag
    print(f"{mm:5d}  {diag/mean_all:8.4f}   {off/Delta_direct:8.4f}   {tot/E0:8.4f}")
# ---- structure of the off-diagonal sum: mirror pairs (m2 = -m1), and bands |m1 - m2| <= b
sel = np.abs(ms) <= Mmax
W_ = np.real(Mfull * ph)                     # contribution of (m1, m2) to the y = 0 energy
idx = {m: i for i, m in enumerate(ms)}
mirror = sum(W_[idx[m], idx[-m]] for m in ms)
print(f"mirror pairs (m, -m): {mirror/Delta_direct:+.4f} of Delta_direct; all off-diagonal within |m| <= {Mmax}: {(np.sum(W_) - np.trace(W_))/Delta_direct:+.4f}")
dm = np.abs(ms[:, None] - ms[None, :])
for b in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512):
    band = np.sum(W_[(dm <= b) & (dm > 0)])
    print(f"  band |m1-m2| <= {b:4d}: {band/Delta_direct:+.4f} of Delta_direct")
sm = ms[:, None] + ms[None, :]
for b in (0, 1, 2, 4, 8, 16, 32):
    band = np.sum(W_[(np.abs(sm) <= b) & (dm > 0)])
    print(f"  anti-band |m1+m2| <= {b:3d}: {band/Delta_direct:+.4f} of Delta_direct")
# ---- mirror term as a 1-D sum and its shift profile
pos = ms > 0
Vp = V[pos]; mp = ms[pos]
assert np.max(np.abs(V[~pos][::-1] - np.conj(Vp))) < 1e-6 * np.max(np.abs(Vp)), "V_{-m} != conj V_m"
S2 = np.sum(Vp ** 2, axis=1)              # sum_h V_m(h)^2, m > 0
def mirror_at(y): return 2 * np.real(np.sum(S2 * np.exp(2j * np.pi * 2 * mp * (y + 1) / Q)))
print("mirror term 2 Re sum_{m>0} e(2m(y+1)/Q) sum_h V_m(h)^2, / Delta_direct, at y = 0, X/8, X/4, X/2, X, 2X, 4X:",
      ' '.join(f"{mirror_at(y)/Delta_direct:+.3f}" for y in (0, X // 8, X // 4, X // 2, X, 2 * X, 4 * X)))
print("direct Delta(y)/Delta_direct at the same y:", ' '.join(f"{(energy_direct(int(y % Q)) - mean_all)/Delta_direct:+.3f}" for y in (0, X // 8, X // 4, X // 2, X, 2 * X, 4 * X)))
cum = np.cumsum(2 * np.real(S2 * np.exp(2j * np.pi * 2 * mp / Q)))
print("mirror term at y=0 restricted to m <= 5, 10, 20, 40, 80, 160, 320, 640 (/ Delta_direct):", ' '.join(f"{cum[min(k, len(cum)) - 1]/Delta_direct:+.3f}" for k in (5, 10, 20, 40, 80, 160, 320, 640)))
