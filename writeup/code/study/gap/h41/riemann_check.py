#!/usr/bin/env python3
"""Lemma 3 check: for a fixed primitive direction v, as the real radius r runs over [R, R+H],
(phi, theta_0) = ({r t}, {floor(r t) N_v / t^2}) is equidistributed on [0,1)^2 (disc, tau_v = 0).
Reports the 2-D discrepancy (star discrepancy estimate on a grid) and the Erdos-Turan-type bound C (1/t + log t / H)."""
import math, random, sys
from math import gcd
import numpy as np

def egcd(a, b):
    if b == 0: return (a, 1, 0)
    g, x, y = egcd(b, a % b); return (g, y, x - (a // b) * y)

def Nv(pp, q):
    g, x, y = egcd(pp, -q)
    if g == -1: x, y = -x, -y
    return (q * x + pp * y) % (pp * pp + q * q)

def disc2d(ph, th, grid=50):
    """max over grid boxes [0,a)x[0,b) of |empirical - a b|"""
    n = len(ph); best = 0.0
    phs = np.sort(ph); ths = th[np.argsort(ph)]
    for i in range(1, grid + 1):
        a = i / grid; m = np.searchsorted(phs, a)
        sub = np.sort(ths[:m])
        for j in range(1, grid + 1):
            b = j / grid
            emp = np.searchsorted(sub, b) / n
            best = max(best, abs(emp - a * b))
    return best

random.seed(7)
R = float(sys.argv[1]) if len(sys.argv) > 1 else 1e5
print(f"R = {R:.0e}; r uniform in [R, R+H]; 20000 samples per case")
print("  (pp, q)      t      lam     H    D2(phi,theta0)   1/t + log t/H   corr")
for (pp, q) in [(7, 2), (23, 11), (53, 28), (131, 70), (311, 170)]:
    t2 = pp * pp + q * q; t = math.sqrt(t2); N = Nv(pp, q); lam = t ** 3 / R
    for H in (5, 50, 500):
        rs = np.array([R + H * random.random() for _ in range(20000)])
        G = rs * t
        ph = G - np.floor(G)
        th = (np.floor(G) * N / t2) % 1.0
        D = disc2d(ph, th)
        print(f"  ({pp:3d},{q:3d})  {t:7.2f}  {lam:8.4f}  {H:4d}   {D:.4f}          {1/t + math.log(t)/H:.3f}       {np.corrcoef(ph, th)[0,1]:+.3f}")
