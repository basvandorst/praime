#!/usr/bin/env python3
"""Model-free differential test: residual energy split by classes of h within one window.
Ratios between h-classes share the window's weight structure, so the ln confound cancels to first order.
Classes (even h only): 3|h vs 3 not| h; 5|h vs not; h <= H/2 vs h > H/2.
Prints e_c = sum_{h in c} E_W(h)^2 / sum_{h in c} R2(h) per class and the ratios."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from origin2 import lam_window, singular_tail
from sympy import primerange
W = 2310

def parts(lam, y, x, hs, S_tail):
    H = hs[-1]; L = 1
    while L < 2 * x: L <<= 1
    F = np.fft.rfft(lam, L); R = np.fft.irfft(F * np.conj(F), L)[:H + 1]
    F2 = np.fft.rfft(lam ** 2, L); R2 = np.fft.irfft(F2 * np.conj(F2), L)[:H + 1]
    n = np.arange(y + 1, y + x + 1)
    Na = np.bincount(n % W, weights=lam, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    main = Cw[hs % W] * (W / x) * (1 - hs / x) * S_tail
    E = R[hs] - main; D = R2[hs]
    even = (hs % 2 == 0)
    out = {}
    for name, m in (('3|h', even & (hs % 3 == 0)), ('3nh', even & (hs % 3 != 0)), ('5|h', even & (hs % 5 == 0)), ('5nh', even & (hs % 5 != 0)),
                    ('lo', even & (hs <= H // 2)), ('hi', even & (hs > H // 2)), ('7|h', even & (hs % 7 == 0)), ('7nh', even & (hs % 7 != 0))):
        out[name] = float(np.sum(E[m] ** 2) / np.sum(D[m]))
    return out

def ratios(o):
    return o['3|h'] / o['3nh'], o['5|h'] / o['5nh'], o['7|h'] / o['7nh'], o['lo'] / o['hi']

if __name__ == "__main__":
    mode = sys.argv[1]
    js = [int(v) for v in sys.argv[2].split(',')]
    print("window            j   r3=e(3|h)/e(3nh)  r5  r7  r_lo/hi")
    if mode == 'primes':
        anchors = sys.argv[3:]
        for j in js:
            x = 1 << j; H = x // 2; hs = np.arange(1, H + 1); S = singular_tail(hs, max(int(math.sqrt(H)) + 1, 200))
            ys = [int(float(a[2:]) * x) if a.startswith('k:') else int(a) for a in anchors]
            for y0 in ys:
                o = parts(lam_window(y0, x), y0, x, hs, S)
                r = ratios(o)
                print(f"y0={y0:<13d} {j:2d}   {r[0]:.4f}   {r[1]:.4f}   {r[2]:.4f}   {r[3]:.4f}", flush=True)
    else:
        z, nreal = int(sys.argv[3]), int(sys.argv[4])
        odd_p = list(primerange(3, z + 1)); rng = np.random.default_rng(11)
        for j in js:
            x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
            logS = np.zeros(len(hs))
            for p in odd_p:
                if p <= 11: continue
                div = (hs % p == 0)
                logS += np.where(div, math.log((1 - 1 / p) / (1 - 1 / p) ** 2), math.log((1 - 2 / p) / (1 - 1 / p) ** 2))
            S = np.exp(logS)
            n = np.arange(1, x + 1); rs = []
            for r_ in range(nreal):
                s = (n & 1).astype(bool)
                for p in odd_p:
                    s &= (n % p != rng.integers(0, p))
                o = parts(s.astype(np.float64), 0, x, hs, S); rs.append(ratios(o))
            rs = np.array(rs)
            print(f"null z={z} n={nreal}  {j:2d}   " + '   '.join(f"{rs[:,i].mean():.4f}+-{rs[:,i].std(ddof=1):.4f}" for i in range(4)), flush=True)
