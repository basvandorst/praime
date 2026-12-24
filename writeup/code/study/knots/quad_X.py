# Raw quadruple sums by cutoff X, per class: Q31_X = E[(A^3 - 3 A P2A + 2A) B], Q13_X, Q22_X = E[(A^2 - P2A)(B^2 - P2B)], with A, B over primes <= X (classes 1 / 3 mod 4);
# and the pair sums T_AA = E[A^2 - P2A], T_AB = E[AB], T_BB; Wick values 3 T_AA T_AB, 3 T_BB T_AB, T_AA T_BB + 2 T_AB^2.
import sys, math, numpy as np
P0 = int(sys.argv[1]); u = float(sys.argv[2]); XS = [100, 200, 400, 800, 1200, P0]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1
tabs = {int(p): (-np.ones(p, dtype=np.int8)) for p in Q}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
acc = {(c, X): np.zeros(7) for c in (1, 3) for X in XS}   # W, W*Q31, W*Q13, W*Q22, W*TAA, W*TAB, W*TBB
SEG = 600_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); epsk = np.where(k % 4 == 1, 1, -1).astype(np.int8)
    for c in (1, 3):
        m = (k % 4 == c); kk = k[m]; ww = w[m]; ek = epsk[m]
        A = np.zeros(len(kk)); PA = np.zeros(len(kk)); B = np.zeros(len(kk)); PB = np.zeros(len(kk)); xi = 0
        def flush(X):
            e3A = A**3 - 3 * A * PA + 2 * A; e3B = B**3 - 3 * B * PB + 2 * B; e2A = A * A - PA; e2B = B * B - PB
            acc[(c, X)] += [ww.sum(), (ww * e3A * B).sum(), (ww * A * e3B).sum(), (ww * e2A * e2B).sum(), (ww * e2A).sum(), (ww * A * B).sum(), (ww * e2B).sum()]
        for p in Q:
            p = int(p)
            while p > XS[xi]: flush(XS[xi]); xi += 1
            v = tabs[p][kk % p].astype(float)
            if p % 4 == 1: A += v; PA += (v != 0)
            else: B += v * ek; PB += (v != 0)
        flush(XS[xi])
print('P = %d, u = %.2f: raw quadruple sums by cutoff X vs Wick products' % (P, u))
for c in (1, 3):
    for X in XS:
        a = acc[(c, X)] / acc[(c, X)][0]; Q31, Q13, Q22, TAA, TAB, TBB = a[1:]
        print('class %d X=%4d: Q31 %+8.1f (Wick %+8.1f, diff %+8.1f) | Q13 %+8.1f (Wick %+8.1f, diff %+8.1f) | Q22 %+8.1f (Wick %+8.1f, diff %+8.1f) | TAA %+.2f TAB %+.2f TBB %+.2f' % (c, X, Q31, 3 * TAA * TAB, Q31 - 3 * TAA * TAB, Q13, 3 * TBB * TAB, Q13 - 3 * TBB * TAB, Q22, TAA * TBB + 2 * TAB**2, Q22 - TAA * TBB - 2 * TAB**2, TAA, TAB, TBB), flush=True)
