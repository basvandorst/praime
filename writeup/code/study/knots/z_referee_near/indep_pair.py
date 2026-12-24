# Independent recomputation of the per-class pair terms (kernel units) for cell [60000, 90000), classes 1 and 5 mod 8,
# at lambda = 1 and 4. Own code: Legendre symbol via Euler's criterion (pow), column sums by residue tiling, Den over odd squarefree k.
# Kernel units as in z_mod8/z_psi: sum_{k odd sqfree} Phi(k/M) T_k / Den / (npairs / x_c), Phi(x) = x^4 e^{-x^2/2}, k <= 6.5 M.
import math, sys, numpy as np
from sympy import primerange
x1, x2 = 60000, 90000
xc = math.sqrt(x1 * x2)
lams = [1.0, 4.0]
KMAX = int(6.5 * max(lams) * xc) + 1
# odd squarefree mask (own sieve)
sqf = np.ones(KMAX + 1, dtype=bool); sqf[0] = False
d = 2
while d * d <= KMAX:
    sqf[d * d::d * d] = False; d += 1
ks = np.nonzero(sqf)[0]; ks = ks[ks % 2 == 1]
S = {1: np.zeros(len(ks), dtype=np.int64), 5: np.zeros(len(ks), dtype=np.int64)}
P = {1: np.zeros(len(ks), dtype=np.int64), 5: np.zeros(len(ks), dtype=np.int64)}
N = {1: 0, 5: 0}
for p in primerange(x1, x2):
    c = p % 8
    if c not in (1, 5): continue
    N[c] += 1
    # Legendre table by Euler's criterion for residues 0..p-1 (independent of the squares-table method)
    r = np.arange(p, dtype=np.int64)
    e = np.ones(p, dtype=np.int64); base = r.copy(); ex = (p - 1) // 2
    while ex:
        if ex & 1: e = (e * base) % p
        base = (base * base) % p; ex >>= 1
    t = np.where(e == 1, 1, np.where(e == p - 1, -1, 0)).astype(np.int8)
    v = t[ks % p]
    S[c] += v; P[c] += (v != 0)
print('N1=%d N5=%d xc=%.1f nk=%d' % (N[1], N[5], xc, len(ks)))
for lam in lams:
    M = lam * xc
    w = (ks / M) ** 4 * np.exp(-(ks / M) ** 2 / 2); Den = w.sum()
    out = []
    for (a, b) in [(1, 1), (5, 5), (1, 5)]:
        if a == b:
            T = S[a].astype(float) ** 2 - P[a]; npairs = N[a] * (N[a] - 1)
        else:
            T = S[a].astype(float) * S[b]; npairs = N[a] * N[b]
        out.append((w * T).sum() / Den / (npairs / xc))
    D = (out[0] + out[1] - 2 * out[2]) / 4
    print('lam %.2f | pair11 %+.3f pair55 %+.3f pair15 %+.3f | D %+.3f | 11-55 %+.3f' % (lam, *out, D, out[0] - out[1]))
