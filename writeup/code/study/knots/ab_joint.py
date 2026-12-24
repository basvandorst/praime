# Diagnostic for the within-class kurtosis (KNOTS 9o open item): per class k mod 4, the separate cumulants of A_k, B_k and their joint moments.
import sys, math, numpy as np
P0 = int(sys.argv[1]); u = float(sys.argv[2])
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1
tabs = [(-np.ones(p, dtype=np.int8)) for p in Q]
for t, p in zip(tabs, Q): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
names = ['W', 'A2', 'B2', 'AB', 'A4', 'B4', 'A2B2', 'A3B', 'AB3', 'Ak8_1', 'Ak8_5']
acc = {c: dict((n, 0.0) for n in names) for c in (1, 3)}
SEG = 4_000_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]
    A = np.zeros(len(k)); B = np.zeros(len(k))
    for p, t in zip(Q, tabs):
        v = t[k % p].astype(float)
        if p % 4 == 1: A += v
        else: B += v
    w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
    for c in (1, 3):
        m = (k % 4 == c); a = A[m]; b = B[m]; ww = w[m]; d = acc[c]
        d['W'] += ww.sum(); d['A2'] += (ww * a * a).sum(); d['B2'] += (ww * b * b).sum(); d['AB'] += (ww * a * b).sum()
        d['A4'] += (ww * a**4).sum(); d['B4'] += (ww * b**4).sum(); d['A2B2'] += (ww * a * a * b * b).sum(); d['A3B'] += (ww * a**3 * b).sum(); d['AB3'] += (ww * a * b**3).sum()
        m8 = (k[m] % 8 == 1); d['Ak8_1'] += (ww[m8] * (a[m8] + (1 if c == 1 else -1) * b[m8])**2).sum() / 1.0; d['Ak8_5'] += ww[m8].sum()
for c in (1, 3):
    d = acc[c]; W = d['W']; A2 = d['A2'] / W; B2 = d['B2'] / W; AB = d['AB'] / W; A4 = d['A4'] / W; B4 = d['B4'] / W; A2B2 = d['A2B2'] / W
    kA = (A4 - 3 * A2**2) / A2**2; kB = (B4 - 3 * B2**2) / B2**2; cross4 = (A2B2 - A2 * B2 - 2 * AB**2) / (A2 * B2)
    eps = 1 if c == 1 else -1; S2 = A2 + B2 + 2 * eps * AB
    S4 = A4 + B4 + 6 * A2B2 + 4 * eps * (d['A3B'] + d['AB3']) / W
    A3B = d['A3B'] / W; AB3 = d['AB3'] / W; k31 = A3B - 3 * A2 * AB; k13 = AB3 - 3 * B2 * AB; k22 = A2B2 - A2 * B2 - 2 * AB * AB; k40 = A4 - 3 * A2**2; k04 = B4 - 3 * B2**2
    print('   cumulants: k40 = %.1f, k04 = %.1f, k31 = %.1f, k13 = %.1f, k22 = %.1f; kappa4(S) from them = %.1f (= k40 + k04 + 4 eps (k31 + k13) + 6 k22); direct = %.1f' % (k40, k04, k31, k13, k22, k40 + k04 + 4 * eps * (k31 + k13) + 6 * k22, S4 - 3 * S2**2))
    print('k = %d mod 4: Var A = %.2f (kappa4/Var^2 = %+.4f), Var B = %.2f (%+.4f), E[AB] = %.2f, corr = %+.4f; joint excess (E[A^2B^2] - E[A^2]E[B^2] - 2E[AB]^2)/(E[A^2]E[B^2]) = %+.4f; S: Var %.2f, kappa4/Var^2 %+.4f; sub-class k = 1 mod 8: Var S = %.2f' % (c, A2, kA, B2, kB, AB, AB / math.sqrt(A2 * B2), cross4, S2, (S4 - 3 * S2**2) / S2**2, d['Ak8_1'] / d['Ak8_5']), flush=True)
