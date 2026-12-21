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
    r = (E ** 2 / np.maximum(m2, 1e-300))[1::2]; Hq = len(r)
    print(f"  {name:28s}: mean_h r = {r.mean():.3f}; quarters of h: " + ' '.join(f"{r[i*Hq//4:(i+1)*Hq//4].mean():.3f}" for i in range(4)) + f"; sum E^2 / sum mean = {np.sum(E**2)/np.sum(m2):.3f}")
print(f"x=2^{j} z={z}, {nrep} translates; r(h) = E(h)^2 / mean_translates E(h)^2")
rep(Ep, 'ray [1, x]'); rep(Ec, 'centred [-x/2, x/2)'); rep(Ef[0], 'one translate (control)')
# deficit by singular-series class of the lag (even lags), sum-based within each group
ev = hs % 2 == 0
Sv = S * 2  # S_z tail times the factor 2 for even h (W part aside): only the ranking matters
q = np.quantile(Sv[ev], [0.25, 0.5, 0.75])
groups = {'S lowest quarter': ev & (Sv <= q[0]), 'S second': ev & (Sv > q[0]) & (Sv <= q[1]), 'S third': ev & (Sv > q[1]) & (Sv <= q[2]), 'S top quarter': ev & (Sv > q[2]),
          '3 | h': ev & (hs % 3 == 0), '3 nmid h': ev & (hs % 3 != 0), '15 | h': ev & (hs % 15 == 0), 'gcd(h,105)=1': ev & (np.gcd(hs, 105) == 1)}
print("sum-based ray/translates and centred/translates by lag class (even lags):")
for k, m in groups.items():
    print(f"  {k:18s} n={m.sum():6d}: ray {np.sum(Ep[m]**2)/np.sum(m2[m]):.3f}   centred {np.sum(Ec[m]**2)/np.sum(m2[m]):.3f}   control {np.sum(Ef[0][m]**2)/np.sum(m2[m]):.3f}")
# within a narrow magnitude band, split even lags by the generic variance m2(h) (quartiles): sum-based ray/translates per quartile
band = ev & (hs > x // 8) & (hs <= x // 4)
qq = np.quantile(m2[band], [0.25, 0.5, 0.75])
print("band x/8 < h <= x/4, even lags, quartiles of the generic variance m2(h): ray/translates, centred/translates, control")
for i, (lo, hi) in enumerate([(-np.inf, qq[0]), (qq[0], qq[1]), (qq[1], qq[2]), (qq[2], np.inf)]):
    m = band & (m2 > lo) & (m2 <= hi)
    print(f"  quartile {i+1} (mean m2 {m2[m].mean():.3g}, n={m.sum()}): ray {np.sum(Ep[m]**2)/np.sum(m2[m]):.3f}  centred {np.sum(Ec[m]**2)/np.sum(m2[m]):.3f}  control {np.sum(Ef[0][m]**2)/np.sum(m2[m]):.3f}  share 3|h {np.mean(hs[m] % 3 == 0):.2f}")
# 8p profile: shifted windows [kx+1, (k+1)x] of the pinned pattern, same band and quartiles; ray/translates per quartile and a linear fit E^2 = a + b m2
print("shifted windows [kx+1,(k+1)x]: ray/translates by quartile (band x/8<h<=x/4, even lags) and fit E^2 = a + b m2 over the band's lags")
qs = [band & (m2 > lo) & (m2 <= hi) for lo, hi in [(-np.inf, qq[0]), (qq[0], qq[1]), (qq[1], qq[2]), (qq[2], np.inf)]]
for k in (0, 0.125, 0.25, 0.5, 1, 2, 4, 16, 64):
    y0 = int(k * x); Ek = Evec(blockweight(sieve(y0)), y0, x)
    A_ = np.vstack([np.ones(band.sum()), m2[band]]).T; coef, *_ = np.linalg.lstsq(A_, Ek[band] ** 2, rcond=None)
    print(f"  k={k:<6g}: " + ' '.join(f"{np.sum(Ek[m]**2)/np.sum(m2[m]):.3f}" for m in qs) + f"   a = {coef[0]/1e6:.2f}e6, b = {coef[1]:.3f}")
# CORRECTION CHECK: quartiles by the noisy m2 select on noise. Redo with (a) fresh translates as control, (b) quartiles by the deterministic full singular series S_full(h) (p >= 3).
from sympy import primerange as _pr
logS = np.zeros(len(hs))
for p in _pr(3, z + 1):
    logS += np.where(hs % p == 0, -np.log(1 - 1 / p), np.log((1 - 2 / p) / (1 - 1 / p) ** 2))
Sfull = np.exp(logS)
fresh = [Evec(blockweight(sieve(y0)), y0, x) for y0 in rng.integers(1 << 28, 1 << 30, 4)]
print("fresh translates (not in m2), quartiles by noisy m2:", ' | '.join(' '.join(f"{np.sum(F[m]**2)/np.sum(m2[m]):.3f}" for m in qs) for F in fresh))
qS = np.quantile(Sfull[band], [0.25, 0.5, 0.75])
qsS = [band & (Sfull > lo) & (Sfull <= hi) for lo, hi in [(-np.inf, qS[0]), (qS[0], qS[1]), (qS[1], qS[2]), (qS[2], np.inf)]]
print("quartiles by S_full(h) (deterministic), n per quartile:", [int(m.sum()) for m in qsS], "mean S:", [f"{Sfull[m].mean():.2f}" for m in qsS])
print("  ray      :", ' '.join(f"{np.sum(Ep[m]**2)/np.sum(m2[m]):.3f}" for m in qsS))
print("  centred  :", ' '.join(f"{np.sum(Ec[m]**2)/np.sum(m2[m]):.3f}" for m in qsS))
print("  fresh x4 :", ' | '.join(' '.join(f"{np.sum(F[m]**2)/np.sum(m2[m]):.3f}" for m in qsS) for F in fresh))
for k in (0.25, 1, 4, 64):
    y0 = int(k * x); Ek = Evec(blockweight(sieve(y0)), y0, x)
    print(f"  k={k:<5g}  :", ' '.join(f"{np.sum(Ek[m]**2)/np.sum(m2[m]):.3f}" for m in qsS))
