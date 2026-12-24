# Chebyshev bias of the prime Legendre sums at small non-square ell: mean over ell of sum_{p <= P, p = 1 mod 4} (ell/p) and of the p^{-1/2}-weighted sum,
# compared with the explicit-formula first-order bias (prime squares): B0(P) = -(1/2) * #{p <= sqrt P, p = 1 mod 4}-type term; we fit nothing, we print both.
import sys, math, numpy as np
for P0 in (400, 2000, 10000):
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1]; P = int(Q[-1])
    tabs = [(-np.ones(p, dtype=np.int8)) for p in Q]
    for t, p in zip(tabs, Q): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
    L = np.arange(1, 301); S0 = np.zeros(len(L)); S1 = np.zeros(len(L))
    for p, t in zip(Q, tabs):
        v = t[L % p].astype(float); S0 += v; S1 += v / math.sqrt(p)
    ns = np.array([math.isqrt(int(l))**2 != l for l in L])
    # explicit-formula first-order bias: sum_{p<=P} chi(p) log p ~ -theta(sqrt P) restricted; for p = 1 mod 4 and non-square ell, chi(p^2)=1:
    # sum_{p <= P, p=1(4)} chi(p) ~ -(1/2) pi_1(sqrt P) * (log sqrt P / log P)... we print the simple proxies  -pi_1(sqrt(P))/1 and -sqrt(P)/(2 log P)
    pi1 = ((Q <= math.sqrt(P))).sum()
    print('P = %d: mean over nonsquare ell <= 300 of sum_p (ell/p) = %+.3f (sd %.2f), weighted sum_p (ell/p)/sqrt p = %+.4f (sd %.3f);  proxies: -pi_1(sqrt P) = %d, -sqrt(P)/(2 log P) = %.2f, -(1/4) ln ln P = %.3f' % (P, S0[ns].mean(), S0[ns].std(), S1[ns].mean(), S1[ns].std(), -pi1, -math.sqrt(P) / (2 * math.log(P)), -0.25 * math.log(math.log(P))))
    for lo, hi in ((1, 30), (30, 100), (100, 300)):
        m = ns & (L >= lo) & (L < hi); print('     ell in [%d,%d): mean S0 = %+.3f, mean S1 = %+.4f, mean S1^2 - sigma = %+.4f' % (lo, hi, S0[m].mean(), S1[m].mean(), (S1[m]**2).mean() - (1.0 / Q).sum()))
