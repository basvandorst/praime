"""Lane C, experiment 1b.  Legendre matrix L_ij = (p_i/p_j) of the first N primes 1 mod 4 (symmetric by reciprocity).
Controls: (a) independent fair signs, symmetric, zero diagonal; (b) Jacobi matrix J_ij = (a_i/a_j) of N random
integers 1 mod 4 of the same size (symmetric by reciprocity; 0 when not coprime): characters without primality.
Readings: scaled spectrum (lmax, lmin, 4th moment), and the 2-step overlap M_ik = sum_j L_ij L_jk (i != k):
its mean and its mean square, which fix tr L^4 = sum_ik M_ik^2.  Fair signs: E M = 0, E M^2 = N - 2.
"""
import sys, math, numpy as np
from sympy import primerange, jacobi_symbol
from math import gcd
rng = np.random.default_rng(1)

def primes_1mod4(N):
    out = []
    for p in primerange(5, 10**9):
        if p % 4 == 1:
            out.append(p)
            if len(out) == N: break
    return np.array(out, dtype=np.int64)

def sym_matrix(a, jac=False):
    n = len(a); M = np.zeros((n, n), dtype=np.int8)
    for j in range(n):
        q = int(a[j])
        if not jac:
            e = (q - 1) // 2
            for i in range(j):
                r = pow(int(a[i]) % q, e, q); M[i, j] = 1 if r == 1 else -1
        else:
            for i in range(j):
                M[i, j] = jacobi_symbol(int(a[i]), q)
    return M + M.T

def readings(L):
    n = L.shape[0]; Lf = L.astype(np.float64)
    w = np.linalg.eigvalsh(Lf) / math.sqrt(n)
    M2 = Lf @ Lf; off = ~np.eye(n, dtype=bool)
    M = M2[off]
    return dict(lmax=w[-1], lmin=w[0], m4=np.mean(w**4), meanM=M.mean(), meanM2=np.mean(M**2) / (n - 2),
                zeros=np.mean(L == 0))

def main(N, nctl=20):
    P = primes_1mod4(N)
    L = sym_matrix(P)
    obs = readings(L)
    A_ctl = {k: [] for k in obs}; B_ctl = {k: [] for k in obs}
    for _ in range(nctl):
        R = np.triu(rng.integers(0, 2, (N, N)) * 2 - 1, 1); R = R + R.T
        for k, v in readings(R).items(): A_ctl[k].append(v)
    for _ in range(max(3, nctl // 4)):
        A = np.sort(4 * rng.integers(P[0] // 4, P[-1] // 4, N) + 1)
        J = sym_matrix(A, jac=True)
        for k, v in readings(J).items(): B_ctl[k].append(v)
    print('N = %d, primes 1 mod 4 up to %d' % (N, P[-1]))
    print('%-8s %10s | %10s %8s %7s | %10s %8s %7s' % ('stat', 'primes', 'fair', 'sd', 'z', 'jacobi', 'sd', 'z'))
    out = {}
    for k in obs:
        a = np.array(A_ctl[k]); b = np.array(B_ctl[k])
        za = (obs[k] - a.mean()) / a.std() if a.std() > 0 else float('nan')
        zb = (obs[k] - b.mean()) / b.std() if b.std() > 0 else float('nan')
        out[k] = (obs[k], a.mean(), a.std(), za, b.mean(), b.std(), zb)
        print('%-8s %10.4f | %10.4f %8.4f %7.2f | %10.4f %8.4f %7.2f' % (k, *out[k]))
    return out

if __name__ == '__main__':
    for N in [int(x) for x in sys.argv[1:]] or [400]:
        main(N)
