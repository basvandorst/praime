# Step 1: AFE check and diagonal terms for E[L(1/2,chi_k)] and E[L(1/2,chi_k)^2] over the family saved by lmom_exact.py.
import sys, math, numpy as np
from scipy.special import gammaincc, gamma, loggamma
from scipy.integrate import quad
d = np.load(sys.argv[1]); k = d['k'].astype(float); w = d['w']; L = d['L']; M = float(sys.argv[2])
def V1(y): return gammaincc(0.25, math.pi * y * y)          # Gamma(1/4, pi y^2)/Gamma(1/4);  L(1/2) = 2 sum chi(n) n^-1/2 V1(n/sqrt q)
# V2(y) = (1/2 pi i) int [Gamma(1/4+s/2)/Gamma(1/4)]^2 y^-s ds/s  on Re s = 1;  L(1/2)^2 = 2 sum d(n) chi(n) n^-1/2 V2(n pi / q)
def V2_scalar(y, c=1.0):
    f = lambda t: (np.exp(2 * loggamma(0.25 + (c + 1j * t) / 2) - 2 * loggamma(0.25)) * y ** (-(c + 1j * t)) / (c + 1j * t)).real
    v, _ = quad(f, -60, 60, limit=400); return v / (2 * math.pi)
YG = np.exp(np.linspace(math.log(1e-5), math.log(60.0), 700)); V2G = np.array([V2_scalar(y) for y in YG])
def V2(y): return np.interp(np.log(np.maximum(y, 1e-5)), np.log(YG), V2G, right=0.0)
print('V2(1e-4) = %.6f (should -> 1), V2(1) = %.6f, V2(10) = %.3e, V2(40) = %.3e' % (V2(1e-4), V2(1.0), V2(10.0), V2(40.0)))
# AFE check on 3 conductors with the exact character values (Kronecker via Jacobi)
def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
def kron(D, n):
    r = 1
    while n % 2 == 0:
        n //= 2; r *= 1 if D % 8 in (1, 7) else -1
    return r * jacobi(D, n)
for i in (0, len(k) // 2, len(k) - 1):
    q = int(k[i]); n = np.arange(1, int(8 * q) + 1); chi = np.array([kron(q, int(x)) for x in n])
    dn = np.zeros(len(n)); 
    for a in range(1, len(n) + 1): dn[a - 1::a] += 1
    afe1 = 2 * (chi / np.sqrt(n) * V1(n / math.sqrt(q))).sum(); afe2 = 2 * (dn * chi / np.sqrt(n) * V2(n * math.pi / q)).sum()
    print('q = %d: PARI L = %.6f, AFE L = %.6f; PARI L^2 = %.6f, AFE L^2 = %.6f' % (q, L[i], afe1, L[i]**2, afe2))
# diagonal terms over the family
def coprime_mask(m):
    mask = np.ones(len(k), dtype=bool)
    for p in set(int(x) for x in sympy_factor(m)): mask &= (k % p != 0)
    return mask
from sympy import primefactors as sympy_factor
W = w.sum(); diag1 = 0.0; diag2 = 0.0
for m in range(1, 1500):
    cm = coprime_mask(m)
    if m < 40: diag1 += 2 / m * (w * cm * V1(m * m / np.sqrt(k))).sum() / W
    diag2 += 2 * len([1 for _ in range(1)]) * 0  # placeholder
    dm2 = 1
    for p in sympy_factor(m): dm2 *= (2 * int(round(math.log(m, p) if False else 0)) + 1) if False else 1
    # d(m^2) = prod (2 e_p + 1)
    mm = m; dm2 = 1
    for p in sympy_factor(m):
        e = 0
        while mm % p == 0: mm //= p; e += 1
        dm2 *= 2 * e + 1
    diag2 += 2 * dm2 / m * (w * cm * V2(m * m * math.pi / k)).sum() / W
m1 = (w * L).sum() / W; m2 = (w * L * L).sum() / W
print('E[L] exact = %.6f, diagonal = %.6f (diff %+.5f);  E[L^2] exact = %.6f, diagonal = %.6f (off-diagonal = exact - diag = %+.5f)' % (m1, diag1, m1 - diag1, m2, diag2, m2 - diag2), flush=True)
np.savez('v2tab.npz', YG=YG, V2G=V2G)
