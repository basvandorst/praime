# Column sums of the Legendre matrix for one cell of primes: S_k = sum_{p in cell, p = 1 mod 4} (k/p), P_k = #{p in cell, p not | k},
# for odd squarefree k <= 7.5 M. Saves k, S, P (npz). Usage: colsum.py M a b out.npz   (cell = [aM, bM))
import sys, math, numpy as np; from sympy import primerange
M = float(sys.argv[1]); a = float(sys.argv[2]); b = float(sys.argv[3]); out = sys.argv[4]
Q = np.array([p for p in primerange(int(a * M), int(b * M) + 1) if p % 4 == 1 and a * M <= p < b * M])
tabs = {}
for p in Q:
    t = -np.ones(int(p), dtype=np.int8); t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1; tabs[int(p)] = t
KMAX = int(7.5 * M) + 1; SEG = 300_000; ks = []; Ss = []; Ps = []
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; S = np.zeros(len(k), dtype=np.int64); P = np.zeros(len(k), dtype=np.int64)
    for p in Q:
        v = tabs[int(p)][k % p]; S += v; P += (v != 0)
    ks.append(k); Ss.append(S); Ps.append(P)
k = np.concatenate(ks); S = np.concatenate(Ss); P = np.concatenate(Ps)
np.savez(out, k=k, S=S, P=P, Q=Q, M=M, a=a, b=b)
print('M=%g cell=[%g,%g) N=%d primes, %d moduli, saved %s' % (M, a, b, len(Q), len(k), out))
