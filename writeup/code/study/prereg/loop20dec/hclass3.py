#!/usr/bin/env python3
"""Three discriminators for the 3|h class effect at x = 2^j.
mode bins   : primes (Lambda), origin vs one far window: normalized variance E^2/D in 32 bins of h, per class, and the ratio.
mode const  : prime indicator with constant weight 1 (no ln), r3 = v(3|h)/v(3nh) for the k list.
mode pinned : z-rough numbers (odd, coprime to odd primes <= z), constant weight, truncated S_z; r3 for the k list.
"""
import numpy as np, sys, math
sys.path.insert(0, '.')
from origin2 import lam_window, singular_tail
from sympy import primerange
W = 2310

def tail_z(hs, z):
    logS = np.zeros(len(hs))
    for p in primerange(13, z + 1):
        div = (hs % p == 0)
        logS += np.where(div, math.log((1 - 1 / p) / (1 - 1 / p) ** 2), math.log((1 - 2 / p) / (1 - 1 / p) ** 2))
    return np.exp(logS)

def resid(f, y0, x, hs, S):
    H = hs[-1]; L = 1
    while L < 2 * x: L <<= 1
    F = np.fft.rfft(f, L); R = np.fft.irfft(F * np.conj(F), L)[:H + 1]
    F2 = np.fft.rfft(f ** 2, L); R2 = np.fft.irfft(F2 * np.conj(F2), L)[:H + 1]
    n = np.arange(y0 + 1, y0 + x + 1)
    Na = np.bincount(n % W, weights=f, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    main = Cw[hs % W] * (W / x) * (1 - hs / x) * S
    return R[hs] - main, R2[hs]

def r3(E, D, hs):
    even = hs % 2 == 0
    out = []
    for m in (even & (hs % 3 == 0), even & (hs % 3 != 0)):
        Ec = E[m]; out.append(((Ec - Ec.mean()) ** 2).sum() / D[m].sum())
    return out[0] / out[1], out[0], out[1]

if __name__ == "__main__":
    mode = sys.argv[1]; j = int(sys.argv[2]); x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
    if mode == 'bins':
        S = singular_tail(hs, max(int(math.sqrt(H)) + 1, 200))
        far = int(sys.argv[3])
        res = {}
        for name, y0 in (('origin', 0), ('far', far)):
            E, D = resid(lam_window(y0, x), y0, x, hs, S)
            res[name] = (E, D)
        even = hs % 2 == 0
        nb = 16; edges = np.linspace(0, H, nb + 1)
        print(f"x=2^{j}; per bin of h: v = sum E^2 / sum D for 3|h and 3nh, origin and far (y0={far}); last col ratio_origin/ratio_far")
        print("h-bin        v3_o   vn_o   r_o  |  v3_f   vn_f   r_f  | r_o/r_f")
        for b in range(nb):
            m = (hs > edges[b]) & (hs <= edges[b + 1]) & even
            row = []
            for name in ('origin', 'far'):
                E, D = res[name]
                m3 = m & (hs % 3 == 0); mn = m & (hs % 3 != 0)
                v3 = (E[m3] ** 2).sum() / D[m3].sum(); vn = (E[mn] ** 2).sum() / D[mn].sum()
                row += [v3, vn, v3 / vn]
            print(f"{int(edges[b]):>7d}-{int(edges[b+1]):<7d} {row[0]:.3f} {row[1]:.3f} {row[2]:.3f} | {row[3]:.3f} {row[4]:.3f} {row[5]:.3f} | {row[2]/row[5]:.3f}")
    elif mode == 'const':
        S = singular_tail(hs, max(int(math.sqrt(H)) + 1, 200))
        print(f"x=2^{j} prime indicator, constant weight")
        for a in sys.argv[3:]:
            y0 = int(float(a[2:]) * x) if a.startswith('k:') else int(a)
            lam = lam_window(y0, x); n = np.arange(y0 + 1, y0 + x + 1)
            f = (np.abs(lam - np.log(n)) < 1e-9).astype(np.float64)
            E, D = resid(f, y0, x, hs, S)
            r, a3, an = r3(E, D, hs)
            print(f"{a:<12s} r3={r:.4f}  v3={a3:.4f} vnh={an:.4f}", flush=True)
    elif mode == 'pinned':
        z = int(sys.argv[3]); odd_p = list(primerange(3, z + 1)); S = tail_z(hs, z)
        print(f"x=2^{j} z-rough numbers, z={z}, constant weight, truncated S_z")
        for a in sys.argv[4:]:
            y0 = int(float(a[2:]) * x) if a.startswith('k:') else int(a)
            n = np.arange(y0 + 1, y0 + x + 1); s = (n & 1).astype(bool)
            for p in odd_p: s &= (n % p != 0)
            f = s.astype(np.float64)
            E, D = resid(f, y0, x, hs, S)
            r, a3, an = r3(E, D, hs)
            print(f"{a:<12s} r3={r:.4f}  v3={a3:.4f} vnh={an:.4f}  count={int(f.sum())}", flush=True)
