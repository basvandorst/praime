"""Loop 24: profile of the small-moduli correlations of the primes' Legendre matrix.
S_l = sum_{p <= P, p = 1 mod 4} (l/p) p^{-1/2},  sigma_l = sum_{p not | l} 1/p,  R(l) = S_l^2 - sigma_l, for non-square l <= LMAX, in log-spaced bins.
Model (prime-square term of the explicit formula + Keating-Snaith symplectic mean of ln L(1/2)):  E[S_l] ~ (1/2)(ln ln l - ln ln P) + c0.
Usage: rprofile.py P LMAX
"""
import sys, math, numpy as np
P0 = int(sys.argv[1]); LMAX = int(sys.argv[2])
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0]; Q = [int(q) for q in pr[(pr % 4 == 1) & (pr >= 5)]]; N = len(Q); P = Q[-1]
ls = np.arange(LMAX + 1)
S = np.zeros(LMAX + 1); sig = np.zeros(LMAX + 1)
for q in Q:
    t = np.full(q, -1, dtype=np.int8); t[0] = 0; t[(np.arange(1, (q + 1) // 2) ** 2) % q] = 1
    v = t[ls % q]; S += v * q ** -0.5; sig += (v != 0) / q
R = S * S - sig
issq = np.zeros(LMAX + 1, dtype=bool); issq[np.arange(1, int(math.isqrt(LMAX)) + 1) ** 2] = True
ok = ~issq; ok[0] = False
print('P = %d, N = %d, sigma_P = sum_{p=1(4)} 1/p = %.4f, ln ln P = %.4f' % (P, N, sum(1 / q for q in Q), math.log(math.log(P))))
print('%10s %10s %8s %8s %8s %8s | %9s' % ('l range', 'count', 'mean S', 'sd S', 'mean R', 'se R', 'model E[S] = (1/2)(lnln l - lnln P)'))
edges = [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536, 131072, 262144, 524288, 1048576]
edges = [e for e in edges if e <= LMAX + 1] + [LMAX + 1]
for a, b in zip(edges[:-1], edges[1:]):
    m = ok[a:b]; Sv = S[a:b][m]; Rv = R[a:b][m]
    if len(Sv) == 0: continue
    lm = math.sqrt(a * (b - 1))
    print('%4d-%5d %10d %+8.3f %8.3f %+8.3f %8.3f | %+9.3f' % (a, b - 1, len(Sv), Sv.mean(), Sv.std(), Rv.mean(), Rv.std() / math.sqrt(len(Rv)), 0.5 * (math.log(math.log(lm)) - math.log(math.log(P)))))
cum = np.cumsum(np.where(ok, R, 0.0)) / np.maximum(np.cumsum(ok), 1)
print('cumulative mean <R>_X at X = 10, 30, 100, 300, 1e3, 3e3, 1e4, 3e4, 1e5, LMAX:', ', '.join('%+.3f' % cum[min(int(x), LMAX)] for x in (10, 30, 100, 300, 1e3, 3e3, 1e4, 3e4, 1e5, LMAX)))
