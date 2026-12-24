# Registration of the square-shift (squarefree-core) decomposition at the k ~ p peak. Uses ONLY primality (counts of
# primes k + m^2, k - m^2 in the cell) and the prime number theorem: no Legendre symbol is computed here.
import numpy as np, math, time
from sympy import primerange
x1, x2 = 300000, 400000
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(primes)
isp = np.zeros(x2 + 1, dtype=bool); isp[primes] = True            # primes = 1 mod 4 only
kmax = int(1.1 * xc) + 1
sq = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(int(0.9 * xc), kmax + 1); ks = ks[(ks % 2 == 1) & sq[ks]]
k1 = ks[ks % 4 == 1]; k3 = ks[ks % 4 == 3]
m = np.arange(2, int(math.sqrt(x2 - x1)) + 2, 2)                 # even m (k odd, k + m^2 odd)
def counts(kk):
    Np = np.zeros(len(kk), int); Nm = np.zeros(len(kk), int)
    for mm in m:
        v = kk + mm * mm; ok = v < x2; Np[ok] += isp[v[ok]]
        v = kk - mm * mm; ok = v >= x1; Nm[ok] += isp[v[ok]]
    return Np, Nm
Np1, Nm1 = counts(k1); Np3, Nm3 = counts(k3)
P = float(N)
own1 = np.mean(((Np1 + Nm1) ** 2 - (Np1 + Nm1)) / P)             # exact c = 1 own term for k = 1 mod 4 (identity)
print("N", N, "K1", len(k1), "K3", len(k3))
print("k = 3 mod 4: square-shift primes", Np3.sum() + Nm3.sum(), "(must be 0: k + m^2 = 3 mod 4)")
print("k = 1 mod 4: mean N1+ %.2f N1- %.2f, own c=1 term (N1^2 - N1)/P = %.4f" % (Np1.mean(), Nm1.mean(), own1))
# PNT-derived expectation of N1 (HL constant averaged over k = 1): sum over even m of 2/ln(k + m^2)
def expN(kk):
    e = np.zeros(len(kk))
    for mm in m:
        v = kk + mm * mm; ok = v < x2; e[ok] += 2 / np.log(v[ok])
        v = kk - mm * mm; ok = v >= x1; e[ok] += 2 / np.log(v[ok])
    return e
E1 = expN(k1)
# HL variance factor over k of the singular series of m^2 + k (odd q): prod_q (1 + 1/(q-1)^2)
F = 1.0
for q in primerange(3, 100000): F *= 1 + 1 / (q - 1) ** 2
pred = np.mean(E1 ** 2 * F) / P
print("PNT/HL-derived c=1 own term: E[N1] mean %.2f, variance factor %.4f, predicted %.4f" % (E1.mean(), F, pred))
