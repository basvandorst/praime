"""Lane C, experiment 1c.  For the first N primes 1 mod 4, M_jk = sum_i (p_i/p_j)(p_i/p_k) = sum over the primes
p_i (i != j, k) of the quadratic character of conductor m = p_j p_k.  Reading: mean of M_jk^2/(N-2) in bins of
u = ln(p_j p_k)/ln(P), P = largest prime.  Fair signs: 1 in every bin.  Hypothesis (written before the run): the
deficit sits at small u (conductor far below P): the character sum over primes beyond its conductor is a sum over
zeros of L(s, chi_m), smaller than a random walk; near u = 2 the sums are random-walk sized.
"""
import sys, math, numpy as np
from sympy import primerange

def primes_1mod4(N):
    out = []
    for p in primerange(5, 10**9):
        if p % 4 == 1:
            out.append(p)
            if len(out) == N: break
    return np.array(out, dtype=np.int64)

def leg_sym(a):
    n = len(a); M = np.zeros((n, n), dtype=np.int8)
    for j in range(n):
        q = int(a[j]); e = (q - 1) // 2
        for i in range(j):
            M[i, j] = 1 if pow(int(a[i]) % q, e, q) == 1 else -1
    return M + M.T

def main(N):
    P = primes_1mod4(N); L = leg_sym(P).astype(np.float64)
    M2 = L @ L
    lp = np.log(P.astype(float)); lnP = lp[-1]
    U = (lp[:, None] + lp[None, :]) / lnP
    off = ~np.eye(N, dtype=bool)
    u = U[off]; m2 = M2[off]**2 / (N - 2)
    edges = np.arange(0.6, 2.01, 0.1)
    print('N = %d, P = %d, lnP = %.2f, overall mean M^2/(N-2) = %.4f, deficit*lnP = %.3f'
          % (N, P[-1], lnP, m2.mean(), (1 - m2.mean()) * lnP))
    print('%6s %8s %10s %8s' % ('u_lo', 'pairs', 'mean', 'se'))
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (u >= a) & (u < b)
        if sel.sum() < 20: continue
        v = m2[sel]
        print('%6.1f %8d %10.4f %8.4f' % (a, sel.sum(), v.mean(), v.std() / math.sqrt(sel.sum() / 2)))
    # the same with p_j fixed small: M_jk^2 as a function of k for the 5 smallest j
    print('row j (p_j) : mean over k of M_jk^2/(N-2)')
    for j in range(6):
        print('  p_j = %5d : %.4f' % (P[j], (M2[j, :]**2)[np.arange(N) != j].mean() / (N - 2)))
    # row sums (sum over primes q of (q/p_j)) : mean square / (N-1)
    s = L.sum(axis=1)
    print('row sums: mean s = %.3f, mean s^2/(N-1) = %.4f' % (s.mean(), (s**2).mean() / (N - 1)))
    np.save('M2_%d.npy' % N, M2); np.save('P_%d.npy' % N, P)

if __name__ == '__main__':
    for N in [int(x) for x in sys.argv[1:]] or [600]:
        main(N)
