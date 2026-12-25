# H3: exact variance of the von Mangoldt sum over short intervals I(g, k), against Keating-Rudnick H (n - h - 2), H = q^k, h = k - 1.
import numpy as np
from lib import *
print("q n k  var  KR=q^k(n-k-1)  ratio   max|Psi-mean|/((m-1) q^(n/2)) (RH bound per character sum: <= 1)")
for q, mmax, ns in ((2, 8, (12, 16, 20)), (3, 6, (9, 12)), (5, 4, (6, 8)), (7, 3, (6, 7))):
    for m in range(2, mmax + 1):
        G = GA(q, m)
        for n in ns:
            k = n - m
            if k < 1: continue
            P = G.psi(n)[n]; mean = q**n / G.N
            var = ((P - mean)**2).mean(); kr = q**k * (n - k - 1)
            print(q, n, k, "%.4g" % var, kr, "%.3f" % (var / kr), "%.3f" % (np.abs(P - mean).max() / ((m - 1) * q**(n/2))))
