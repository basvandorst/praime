#!/usr/bin/env python3
"""Decompose the class effect: for classes 3|h and 3 not|h (even h), report
  z_mean = sum_{h in c} E(h) / sqrt(sum_{h in c} D(h))  (offset in sigma-like units)
  v = sum (E - Ebar_c)^2 / sum D  (variance part), e = sum E^2 / sum D  (total)
  slope b of E(h)/sqrt(D(h)) on S_full(h) (regression within window; 'weight S(h)' test)
Options: --noprimepowers removes Lambda at prime powers."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from origin2 import lam_window, singular_tail
W = 2310

def analyse(y0, x, nopp):
    H = x // 2; hs = np.arange(1, H + 1)
    S_tail = singular_tail(hs, max(int(math.sqrt(H)) + 1, 200))
    lam = lam_window(y0, x)
    if nopp:
        n = np.arange(y0 + 1, y0 + x + 1)
        lam = np.where(np.abs(lam - np.log(n)) < 1e-9, lam, 0.0)
    L = 1
    while L < 2 * x: L <<= 1
    F = np.fft.rfft(lam, L); R = np.fft.irfft(F * np.conj(F), L)[:H + 1]
    F2 = np.fft.rfft(lam ** 2, L); R2 = np.fft.irfft(F2 * np.conj(F2), L)[:H + 1]
    n = np.arange(y0 + 1, y0 + x + 1)
    Na = np.bincount(n % W, weights=lam, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    main = Cw[hs % W] * (W / x) * (1 - hs / x) * S_tail
    E = R[hs] - main; D = R2[hs]
    even = hs % 2 == 0
    # full singular series for even h (p=2 factor 2, odd p via S_tail and small primes 3..11)
    logS = np.log(S_tail) + math.log(2)
    for p in (3, 5, 7, 11):
        div = hs % p == 0
        logS += np.where(div, math.log((1 - 1 / p) / (1 - 1 / p) ** 2), math.log((1 - 2 / p) / (1 - 1 / p) ** 2))
    Sf = np.exp(logS)
    res = {}
    for name, m in (('3|h', even & (hs % 3 == 0)), ('3nh', even & (hs % 3 != 0))):
        Ec, Dc = E[m], D[m]
        z = Ec.sum() / math.sqrt(Dc.sum())
        e = (Ec ** 2).sum() / Dc.sum()
        v = ((Ec - Ec.mean()) ** 2).sum() / Dc.sum()
        res[name] = (z, e, v)
    # regression of E/sqrt(D) on S within even h
    m = even
    yv = E[m] / np.sqrt(D[m]); xv = Sf[m]
    b = np.cov(xv, yv)[0, 1] / np.var(xv, ddof=1)
    return res, b

if __name__ == "__main__":
    nopp = '--noprimepowers' in sys.argv
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    j = int(args[0]); x = 1 << j
    print(f"x=2^{j} noprimepowers={nopp}")
    print("k        z3     e3     v3   |  znh    enh    vnh  |  e3/enh  v3/vnh  slope(E/sqrtD on S)")
    for a in args[1:]:
        y0 = int(float(a[2:]) * x) if a.startswith('k:') else int(a)
        res, b = analyse(y0, x, nopp)
        z3, e3, v3 = res['3|h']; zn, en, vn = res['3nh']
        print(f"{a:<8s} {z3:+6.2f} {e3:.4f} {v3:.4f} | {zn:+6.2f} {en:.4f} {vn:.4f} |  {e3/en:.4f}  {v3/vn:.4f}   {b:+.4f}", flush=True)
