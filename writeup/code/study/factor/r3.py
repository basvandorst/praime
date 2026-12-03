import math, sys
from math import gcd, isqrt
import numpy as np
N = int(sys.argv[1]) if len(sys.argv) > 1 else 58557740025342264479
cr, cm = 0.25, 2.0
r = round(cr * N ** 0.2); m = round(cm * N ** 0.2)
A, Y, P = [], [], []
for a in range(1, r + 1):
    for b in range(1, r // a + 1):
        if gcd(a, b) == 1:
            k = a * b; x0 = isqrt(4 * k * N); x0 += x0 * x0 < 4 * k * N
            A.append(a); Y.append(b - x0); P.append(k)
A = np.array(A); Y = np.array(Y, dtype=np.int64); P = np.array(P)
K = len(A)
assert abs(Y).max() < 2 ** 62 // 4
print(f'N={N} r={r} m={m} K={K} y-range={Y.max()-Y.min():.3e}')
groups = {a: np.where(A == a)[0] for a in range(1, r + 1)}

def energy(Yv, tol, count_product=False):
    """ordered quadruples (s1,s2,s3,s4): a1-a2 = a3-a4, |(y1-y2)-(y3-y4)| <= tol."""
    tot = 0; prod_q = 0
    for d in range(-(r - 1), r):
        parts, pk = [], []
        for a in range(max(1, 1 + d), min(r, r + d) + 1):
            g1, g2 = groups[a], groups[a - d]
            if len(g1) == 0 or len(g2) == 0: continue
            parts.append((Yv[g1][:, None] - Yv[g2][None, :]).ravel())
            if count_product:
                pk.append((P[g1][:, None] * 10 ** 7 + P[g2][None, :]).ravel())
        if not parts: continue
        D = np.sort(np.concatenate(parts))
        hi = np.searchsorted(D, D + tol, side='right')
        c = int((hi - np.arange(len(D)) - 1).sum())        # unordered near pairs i<j
        tot += len(D) + 2 * c
        if count_product:
            keys = np.concatenate(pk)
            _, cnt = np.unique(keys, return_counts=True)
            prod_q += int((cnt.astype(np.int64) ** 2).sum())
    return tot, prod_q

triv = 2 * K * K - K
E, Eprod = energy(Y, m, count_product=True)
print(f'Lehman offsets: energy {E:.4e}  trivial {triv:.4e}  same-product quadruples {Eprod:.4e}')
E0, _ = energy(Y, 0)
print(f'   exact (tol 0) energy {E0:.4e}')
rng = np.random.default_rng(1)
for t in range(3):
    Yr = rng.integers(Y.min(), Y.max() + 1, size=K)
    Er, _ = energy(Yr, m)
    print(f'random y #{t}: energy {Er:.4e}   excess over trivial {Er - triv}')
print(f'Lehman excess over trivial: {E - triv:.4e}; over trivial+product: {E - triv - (Eprod - triv):.4e}')
print(f'BSG scale K^3/1000 = {K**3/1000:.3e}')
