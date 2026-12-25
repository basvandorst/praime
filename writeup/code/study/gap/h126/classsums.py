#!/usr/bin/env python3
"""gapH122: the within-residue-class exponential sums behind Mix(Y) at fixed q, mode k = (0, 1):
S_{q,a}(Y) = sum_{p' == a (mod q), (a,q)=1, lambda_v <= Lam, x_v in band} e(2 abar sqrt(p' Y1 / q)),  abar = a^{-1} mod q,
the phase a_{v,k} G_v / q with a = k_2 pbar (Lemma 1 of h101), Y1 = Y+1.
Reports per q: L (terms per class), |S_{q,a}| rms over a in units of sqrt(L) and of L, |sum_a S_{q,a}| / sqrt(sum L),
and the exponent-pair (1/6, 2/3) bound lambda_1^(1/6) L^(2/3) with lambda_1 = max |f'| over the class (f in the index m, p' = a + qm).
usage: classsums.py Y Lam qmax
"""
import sys, math, numpy as np
Y = int(float(sys.argv[1])); Lam = float(sys.argv[2]); qmax = int(sys.argv[3]); Y1 = Y + 1
A = math.isqrt(Y); z = int(round(Y ** (1 / 3))); nmax = int((Lam * math.sqrt(Y1) / 2) ** (2 / 3))
print(f"Y={Y} nmax={nmax} z={z}")
print(" q   phi  L_per_class  rms|S|/sqrtL  rms|S|/L  max|S|/L  |sum_a S|/sqrt(sumL)  vdC(1/6,2/3)/L  lambda_1")
for q in range(2, qmax + 1):
    Ss = []; Ls = []; lam1 = 0
    for a in range(1, q):
        if math.gcd(a, q) != 1: continue
        ab = pow(a, -1, q)
        pp = np.arange(a if a >= q else a + q, nmax // q + 1, q, dtype=np.int64)
        pp = pp[pp >= q]
        xv2 = Y1 * q / pp
        pp = pp[(xv2 > z * z) & (xv2 <= (A + 1) ** 2)]
        if len(pp) == 0: continue
        ph = 2 * ab * np.sqrt(pp.astype(float) * Y1 / q)
        S = np.exp(2j * np.pi * (ph - np.floor(ph))).sum()
        Ss.append(S); Ls.append(len(pp))
        # f(m) = 2 ab sqrt((a+qm) Y1/q): f'(m) = ab q sqrt(Y1/(q p'))
        lam1 = max(lam1, ab * q * math.sqrt(Y1 / (q * pp.min())))
    if not Ss: continue
    Ss = np.array(Ss); Ls = np.array(Ls, float)
    L = Ls.mean()
    vdc = lam1 ** (1 / 6) * L ** (2 / 3)
    print(f"{q:3d} {len(Ss):4d} {L:9.1f} {np.sqrt((abs(Ss)**2/Ls).mean()):10.2f} {np.sqrt(((abs(Ss)/Ls)**2).mean()):9.3f} {(abs(Ss)/Ls).max():8.3f} {abs(Ss.sum())/math.sqrt(Ls.sum()):12.2f} {vdc/L:12.2f} {lam1:10.3g}")
