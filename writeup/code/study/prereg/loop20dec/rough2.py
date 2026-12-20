#!/usr/bin/env python3
"""Pinned sieve (z-rough numbers, fixed z) in the origin window: is the 'origin effect' a Buchstab-gradient artefact?
(a) pinned, constant weight; (b) pinned, weight 1/d(n) with d(n) = omega(ln n / ln z)/ln z (Buchstab density);
(c) translates [y, y+x], y ~ 2^28, constant weight; (d) random-class sieve at the origin, constant weight.
Same pipeline (W = 2310 conditioning, truncated S_z tail from 13). Reports e = sum E^2 / sum D, and the class ratio r3."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from hclass3 import resid, tail_z
from sympy import primerange

j = int(sys.argv[1]); z = int(sys.argv[2]); nrep = int(sys.argv[3]) if len(sys.argv) > 3 else 0
x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
odd_p = list(primerange(3, z + 1))
S = tail_z(hs, z)
even = hs % 2 == 0

def omega_table(umax, du=1e-3):
    # Buchstab: omega(u) = 1/u on [1,2]; (u omega)' = omega(u-1) for u > 2. Integrate f(u) = u*omega(u).
    us = np.arange(1.0, umax + du, du)
    om = np.zeros(len(us))
    m = us <= 2
    om[m] = 1 / us[m]
    f = us * om
    for i in range(len(us)):
        if us[i] <= 2: continue
        # f'(u) = omega(u-1): trapezoid
        k = int(round((us[i] - 1 - 1.0) / du))  # index of u-1
        k = min(max(k, 0), i - 1)
        f[i] = f[i - 1] + du * 0.5 * (om[k] + om[k - 1 if k > 0 else 0])
        om[i] = f[i] / us[i]
    return us, om

BLK = 1 << 15
def blockweight(s):
    """weight 1/(block density), blocks of BLK, linear interpolation between block centres"""
    cnt = s.reshape(-1, BLK).sum(1).astype(np.float64)
    dens = np.maximum(cnt, 1) / BLK
    centres = (np.arange(len(cnt)) + 0.5) * BLK
    d = np.interp(np.arange(len(s)) + 0.5, centres, dens)
    return np.where(s, 1.0 / d, 0.0)

def stats(E, D):
    e = float(np.sum(E ** 2) / np.sum(D))
    def v(m):
        Ec = E[m]; return ((Ec - Ec.mean()) ** 2).sum() / D[m].sum()
    return e, v(even & (hs % 3 == 0)) / v(even & (hs % 3 != 0))

def sieve(y0, classes):
    n = np.arange(y0 + 1, y0 + x + 1); s = (n & 1).astype(bool)
    for p, a in zip(odd_p, classes): s &= (n % p != a)
    return s

if __name__ == '__main__':
    rng = np.random.default_rng(42)
    
    # (a) and (b)
    s0 = sieve(0, [0] * len(odd_p))
    n = np.arange(1, x + 1)
    E, D = resid(s0.astype(np.float64), 0, x, hs, S); ea, ra = stats(E, D)
    us, om = omega_table(max(2.5, math.log(x) / math.log(z)) + 0.1)
    u = np.log(np.maximum(n, 3)) / math.log(z)
    w = 1.0 / np.interp(np.clip(u, 1.0, us[-1]), us, om)  # 1/omega(u) (the 1/ln z factor is a constant)
    E, D = resid(np.where(s0, w, 0.0), 0, x, hs, S); eb, rb = stats(E, D)
    E, D = resid(blockweight(s0), 0, x, hs, S); ebw, rbw = stats(E, D)
    print(f"x=2^{j} z={z}: pinned const weight: e={ea:.4f} r3={ra:.4f} count={int(s0.sum())}")
    print(f"             pinned block-density weight: e={ebw:.4f} r3={rbw:.4f}")
    print(f"             pinned Buchstab weight: e={eb:.4f} r3={rb:.4f}  (u range {u[z*z-1 if z*z<=x else 0]:.2f}..{u[-1]:.2f}, omega {np.interp(u[z*z-1],us,om):.3f}..{np.interp(u[-1],us,om):.3f})")
    # (c) translates
    ec = []; rc = []
    for r in range(nrep):
        y0 = int(rng.integers(1 << 28, 1 << 30))
        s = sieve(y0, [0] * len(odd_p))
        E, D = resid(blockweight(s), y0, x, hs, S); e_, r_ = stats(E, D); ec.append(e_); rc.append(r_)
    print(f"             translates (y~2^28..2^30, block weight): e={np.mean(ec):.4f}+-{np.std(ec,ddof=1)/math.sqrt(nrep):.4f} (sd1 {np.std(ec,ddof=1):.4f}) r3={np.mean(rc):.4f}+-{np.std(rc,ddof=1)/math.sqrt(nrep):.4f}")
    # (d) random classes at origin
    ed = []; rd = []
    for r in range(nrep):
        s = sieve(0, [int(rng.integers(0, p)) for p in odd_p])
        E, D = resid(blockweight(s), 0, x, hs, S); e_, r_ = stats(E, D); ed.append(e_); rd.append(r_)
    print(f"             random classes at origin (block weight): e={np.mean(ed):.4f}+-{np.std(ed,ddof=1)/math.sqrt(nrep):.4f} (sd1 {np.std(ed,ddof=1):.4f}) r3={np.mean(rd):.4f}+-{np.std(rd,ddof=1)/math.sqrt(nrep):.4f}")
