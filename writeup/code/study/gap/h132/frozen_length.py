#!/usr/bin/env python3
"""gapH132 (loop 867): derived frozen-length deficit. A direction v with lambda_v <= 8 is an edge for every phase; at the frozen
phase its first-line chord has the maximal width W_1 = sqrt(8/lambda) (lattice units) instead of the phase-average
E sqrt(8 phi/lambda) = (2/3) sqrt(8/lambda); the extra collinear points cost rho(x_v) q (W_1 - E W) vertices,
rho(x) = c' Y^(1/3)/x, and rho q = c' (lambda/2)^(1/3).  Deficit per frozen direction: -(c'/3) 2^(7/6) lambda^(-1/6).
usage: frozen_length.py g r [lam_cap]"""
import sys, math
from math import gcd, isqrt
CP = 0.692543094
g, r = int(sys.argv[1]), int(sys.argv[2]); cap = float(sys.argv[3]) if len(sys.argv) > 3 else 8.0
Y = g * g * r; z = int(round(Y ** (1 / 3))); A = isqrt(Y); T = Y ** (1 / 6)
tot = 0.0; cnt = 0; tot2 = 0.0
for r1 in [d for d in range(1, r + 1) if r % d == 0]:
    r2 = r // r1
    a = 1
    while True:
        q = r1 * a * a
        if 2 * (q * q) ** 1.5 / math.sqrt(Y) > cap and q * q > 1: break
        b = 1
        while True:
            p = r2 * b * b; n = q * p
            lam = 2 * n ** 1.5 / math.sqrt(Y)
            if lam > cap: break
            if p >= q and gcd(q, p) == 1:
                xv = math.sqrt(Y * q / p)
                if z < xv <= A:
                    tot += lam ** (-1 / 6); cnt += 1
                    if lam <= 2: tot2 += lam ** (-1 / 6)
            b += 1
        a += 1
        if a > 10 ** 4: break
pred = -(CP / 3) * 2 ** (7 / 6) * tot
print(f"Y={Y} g={g} r={r} T={T:.2f} frozen dirs with lambda<={cap}: {cnt}; sum lambda^(-1/6)={tot:.2f} (lambda<=2 share {tot2/tot if tot else 0:.2f}); predicted deficit {pred:.2f} = {pred/T:.3f} T")
