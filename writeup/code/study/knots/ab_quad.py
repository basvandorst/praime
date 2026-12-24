# Distinct-prime decomposition of the within-class fourth moments (all odd primes, k mod 4 classes).  With a_p = (k/p) in {0, +-1}, P2A = #{p = 1 mod 4, p not | k}:
#   Q31 = E[ sum_{distinct p1,p2,p3; q} a1 a2 a3 b ] = E[(A^3 - 3 A P2A + 2 A) B],   Q13 = E[A (B^3 - 3 B P2B + 2 B)],
#   Q22 = E[ sum_{p1 != p2, q1 != q2} a1 a2 b1 b2 ] = E[(A^2 - P2A)(B^2 - P2B)],  and the degenerate (Wick-like) parts.  P0, u from argv.
import sys, math, numpy as np
P0 = int(sys.argv[1]); u = float(sys.argv[2])
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; N = len(Q); P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1
N1 = int((Q % 4 == 1).sum()); N3 = N - N1
tabs = [(-np.ones(p, dtype=np.int8)) for p in Q]
for t, p in zip(tabs, Q): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
keys = ['W', 'A2', 'B2', 'AB', 'A3B', 'AB3', 'A2B2', 'Q31', 'Q13', 'Q22', 'P2A', 'P2B', 'AP2AB', 'ABP2B', 'A2P2B', 'B2P2A', 'P2AP2B']
acc = {1: dict.fromkeys(keys, 0.0), 3: dict.fromkeys(keys, 0.0)}
SEG = 4_000_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]
    A = np.zeros(len(k), dtype=np.int32); B = np.zeros(len(k), dtype=np.int32); PA = np.zeros(len(k), dtype=np.int32); PB = np.zeros(len(k), dtype=np.int32)
    for p, t in zip(Q, tabs):
        v = t[k % p].astype(np.int32)
        if p % 4 == 1: A += v; PA += (v != 0)
        else: B += v; PB += (v != 0)
    w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
    for cls in (1, 3):
        m = (k % 4 == cls); ww = w[m]; a = A[m].astype(float); b = B[m].astype(float); pa = PA[m].astype(float); pb = PB[m].astype(float)
        d = acc[cls]
        d['W'] += ww.sum(); d['A2'] += (ww * a * a).sum(); d['B2'] += (ww * b * b).sum(); d['AB'] += (ww * a * b).sum()
        d['A3B'] += (ww * a**3 * b).sum(); d['AB3'] += (ww * a * b**3).sum(); d['A2B2'] += (ww * a * a * b * b).sum()
        d['Q31'] += (ww * (a**3 - 3 * a * pa + 2 * a) * b).sum(); d['Q13'] += (ww * a * (b**3 - 3 * b * pb + 2 * b)).sum(); d['Q22'] += (ww * (a * a - pa) * (b * b - pb)).sum()
        d['P2A'] += (ww * pa).sum(); d['P2B'] += (ww * pb).sum(); d['AP2AB'] += (ww * a * pa * b).sum(); d['ABP2B'] += (ww * a * b * pb).sum()
        d['A2P2B'] += (ww * a * a * pb).sum(); d['B2P2A'] += (ww * b * b * pa).sum(); d['P2AP2B'] += (ww * pa * pb).sum()
print('P = %d, u = %.2f, N1 = %d, N3 = %d, M = %.0f' % (P, u, N1, N3, M))
for cls in (1, 3):
    d = {kk: v / acc[cls]['W'] for kk, v in acc[cls].items()}
    k31 = d['A3B'] - 3 * d['A2'] * d['AB']; k13 = d['AB3'] - 3 * d['B2'] * d['AB']; k22 = d['A2B2'] - d['A2'] * d['B2'] - 2 * d['AB'] ** 2
    print('class k = %d mod 4: E[A^2] = %.2f (P2A = %.2f), E[B^2] = %.2f (P2B = %.2f), E[AB] = %.3f' % (cls, d['A2'], d['P2A'], d['B2'], d['P2B'], d['AB']))
    print('   kappa31 = %.1f = Q31 %.1f + degenerate %.1f;  kappa13 = %.1f = Q13 %.1f + degenerate %.1f;  kappa22 = %.1f = Q22 %.1f + degenerate %.1f' % (k31, d['Q31'], k31 - d['Q31'], k13, d['Q13'], k13 - d['Q13'], k22, d['Q22'], k22 - d['Q22']))
    # the degenerate part of kappa31 in closed form: 3 E[A P2A B] - 2 E[AB] - 3 E[A^2] E[AB]  ~ 3 (N1 - E[A^2]) E[AB] when P2A ~ N1 and independent
    print('   check: degenerate31 = 3 E[A P2A B] - 2 E[AB] - 3 E[A^2] E[AB] = %.1f; approximation 3 (P2A - E[A^2]) E[AB] = %.1f' % (3 * d['AP2AB'] - 2 * d['AB'] - 3 * d['A2'] * d['AB'], 3 * (d['P2A'] - d['A2']) * d['AB']), flush=True)
