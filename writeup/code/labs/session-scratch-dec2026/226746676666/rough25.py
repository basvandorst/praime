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
# ---- anti-diagonal bands: B(d) = sum over pairs with m1 + m2 = d of the y=0 contribution
print("B(d)/Delta_direct for d = 0, +-1, +-2, ..., and cumulative over |d| <= D:")
Bd = {}
for d in range(-64, 65):
    mask = (sm == d) & (dm > 0)
    Bd[d] = float(np.sum(W_[mask]))
print("  d:    " + ' '.join(f"{d:+d}:{Bd[d]/Delta_direct:+.3f}" for d in (0, 1, -1, 2, -2, 3, -3, 4, -4, 6, -6, 8, -8, 12, -12, 16, -16, 24, 32, 48, 64)))
cumd = [sum(Bd[d] for d in Bd if abs(d) <= D) / Delta_direct for D in (0, 1, 2, 4, 8, 16, 32, 64)]
print("  cumulative |d| <= 0,1,2,4,8,16,32,64: " + ' '.join(f"{c:+.3f}" for c in cumd))
# ---- phase of sum_h V_m(h)^2: claim e(m(X-1)/Q) exactly (T_m(h) = e(mh/2Q) * real)
S2p = S2  # m > 0
pred = np.exp(2j * np.pi * mp * (X - 1) / Q)
ratio = S2p / pred
print(f"phase check: max |Im(S2_m e(-m(X-1)/Q))| / |S2_m| = {np.max(np.abs(np.imag(ratio)) / np.maximum(np.abs(S2p), 1e-300)):.2e}; min Re ratio / |S2| = {np.min(np.real(ratio) / np.maximum(np.abs(S2p), 1e-300)):.4f}")
Rm = np.real(ratio)
print(f"R_m >= 0 for all m: {np.all(Rm >= -1e-9 * np.max(Rm))}; sum R_m = {Rm.sum():.6g}; mirror term at y=0 = 2 sum R_m cos(2 pi m (X+1)/Q) = {2*np.sum(Rm*np.cos(2*np.pi*mp*(X+1)/Q)):.6g} vs {mirror:.6g}")
# the mirror term as a function of the window centre distance c = y + (X+1)/2, in units of X
cs = np.array([0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0]) * X
print("mirror term / Delta_direct at window centre c/X = " + ' '.join(f"{c/X:g}:{2*np.sum(Rm*np.cos(4*np.pi*mp*c/Q))/Delta_direct:+.3f}" for c in cs))
# ---- the real coefficients w_m(h) = V_m(h) e(-m(X-1)/2Q): sign structure and the per-h cosine series
Wc = np.real(Vp * np.exp(-2j * np.pi * mp[:, None] * (X - 1) / (2 * Q)))     # m > 0 rows, h columns
imag_part = np.max(np.abs(np.imag(Vp * np.exp(-2j * np.pi * mp[:, None] * (X - 1) / (2 * Q))))) / np.max(np.abs(Wc))
print(f"w_m(h) real: max imaginary residue {imag_part:.1e}; fraction of (m,h) with w > 0: {np.mean(Wc > 0):.3f}; positive share of sum |w|: {np.sum(Wc[Wc>0])/np.sum(np.abs(Wc)):.3f}")
print("  by m-range, positive share of sum |w|: " + ' '.join(f"m<={mm}:{np.sum(np.maximum(Wc[:mm],0))/np.sum(np.abs(Wc[:mm])):.3f}" for mm in (5, 20, 80, 320, 640)))
# per-h: E_c(h) = 2 sum_m w_m cos(2 pi m c/Q); rms over c = sqrt(2 sum w^2); ratio |E_c(h)|/rms at c = X/2 (ray), 0, X/4
def Ec(c): return 2 * np.sum(Wc * np.cos(2 * np.pi * mp[:, None] * c / Q), axis=0)
rms = np.sqrt(2 * np.sum(Wc ** 2, axis=0))
for c, name in ((X // 2, 'ray c=X/2'), (0, 'centred c=0'), (X // 4, 'c=X/4'), (X, 'c=X')):
    r = Ec(c) / rms
    print(f"  {name:12s}: mean over h of (E_c(h)/rms_h)^2 = {np.mean(r**2):.3f}; in h-quarters: " + ' '.join(f"{np.mean(r[i*H//4:(i+1)*H//4]**2):.3f}" for i in range(4)))
cs = np.arange(0, 8 * X + 1, X // 8)
prof = [float(np.mean((Ec(c) / rms) ** 2)) for c in cs]
print("  per-lag normalised profile mean_h (E_c/rms)^2 at c/X = 0, 1/8, ..., 8: " + ' '.join(f"{p:.2f}" for p in prof))
