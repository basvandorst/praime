import math, sys
from math import gcd, isqrt
import numpy as np
def zone(a, b, N, wtop):
    rk = math.sqrt(a * b * N); w = wtop
    c = (2 * rk + w) / (2 * a); hw = math.sqrt(4 * rk * w + w * w) / (2 * a)
    return c - hw, c + hw
def run(N):
    r = round(N ** (1 / 3)); sN = math.sqrt(N); Q0, Q1 = sN, 2 * sN
    small, large = [], []
    for a in range(1, isqrt(r) + 1):
        for b in range(a, r // a + 1):
            if gcd(a, b) or True:
                if gcd(a, b) != 1: continue
            if not (0.8 * a <= b <= 4.4 * a): continue
            k = a * b
            x0 = isqrt(4 * k * N); x0 += x0 * x0 < 4 * k * N
            delta0 = x0 - 2 * math.sqrt(k * N)
            if 16 * k <= r:
                w = sN / (4 * r * math.sqrt(k)) + 1
                small.append(zone(a, b, N, w))
            else:
                lo, hi = zone(a, b, N, delta0 + 1)        # superset of the zone of x0
                if hi < Q0 or lo > Q1: continue
                large.append((lo, hi, a, b, k, a * N + b - x0))
    # tau and r'
    from collections import Counter
    tau = max(Counter(t[4] for t in large).values())
    A = np.array([t[2] for t in large]); E = np.array([t[5] for t in large], dtype=np.int64)
    Kp = np.array([t[4] for t in large], dtype=np.int64)
    rmax = 0
    for d in np.unique(A[:, None] - A[None, :]) if len(large) < 3000 else range(-(A.max()-1), A.max()):
        idx = []
        for a in np.unique(A):
            g1 = np.where(A == a)[0]; g2 = np.where(A == a - d)[0]
            if len(g1) == 0 or len(g2) == 0: continue
            D = (E[g1][:, None] - E[g2][None, :]).ravel()
            same = (Kp[g1][:, None] == Kp[g2][None, :]).ravel()
            idx.append(D[~same & (D != 0)])
        if not idx: continue
        D = np.concatenate(idx)
        if len(D):
            _, cnt = np.unique(D, return_counts=True); rmax = max(rmax, int(cnt.max()))
    # greedy packing of ratios outside small zones, each large zone containing <= 1 chosen point
    small.sort()
    def in_small(x):
        return any(lo <= x <= hi for lo, hi in small)      # small list is short
    L = sorted(large, key=lambda t: t[0])
    los = np.array([t[0] for t in L]); his = np.array([t[1] for t in L])
    pts = []; x = Q0
    cand = sorted(set([Q0] + [h + 1e-9 * sN for h in his] + [hi + 1e-9 * sN for lo, hi in small]))
    barrier = Q0
    for x in cand:
        if x < barrier or x > Q1 or in_small(x): continue
        cont = (los <= x) & (his >= x)
        if not cont.any(): continue                          # not covered by large: skip
        pts.append(x); barrier = his[cont].max() + 1e-12 * sN
    M = len(pts); K = len(large)
    bound = min(M / (2 * (1 + tau)), 1.5 * (M * M / max(rmax, 1)) ** (1 / 3))
    print(f'N={N:.3e} r={r}: large pairs K={K}, small pairs {len(small)}, tau={tau}, r\'={rmax}, '
          f'M={M} | bound {bound:.1f}  sqrt(M) {math.sqrt(M):.1f}  ratio {bound/math.sqrt(M):.2f} | '
          f'N^(1/6)={N**(1/6):.1f} N^(2/9)={N**(2/9):.1f}', flush=True)
for N in (10 ** 9 + 7, 10 ** 10 + 39, 3 * 10 ** 10 + 1, 10 ** 11 + 3):
    run(N)
