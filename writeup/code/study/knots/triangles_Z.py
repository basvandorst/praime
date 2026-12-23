"""Triangle density of the Legendre graph of primes p = 1 mod 4 up to P:  L_ij = (p_i/p_j) (symmetric), T3 = Tr L^3 / 6, t3 = T3 / C(N,3).
Random-sign null: t3 ~ 0 +- 1/sqrt(C(N,3)).  Control: the Jacobi graph of N random odd squarefree integers = 1 mod 4 from the same range.
Also Tr L^4 (our u = 2 statistic) for reference.  Written before the run; prediction: primes give t3 outside the null band (sign unknown),
the control stays inside.  P in {20000, 50000, 100000}.
"""
import sys, math, numpy as np, gmpy2
from sympy import factorint
rng = np.random.default_rng(17)

def primes_1mod4(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    p = np.nonzero(s)[0]; return [int(x) for x in p[(p % 4 == 1) & (p >= 5)]]

def legendre_matrix(vals):
    N = len(vals); L = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        a = vals[i]
        for j in range(i + 1, N):
            L[i, j] = L[j, i] = int(gmpy2.jacobi(a, vals[j]))
    return L

def stats(L):
    N = L.shape[0]; L2 = L @ L
    tr3 = float((L2 * L).sum()); tr4 = float((L2 * L2).sum())
    T3 = tr3 / 6; ntri = math.comb(N, 3)
    return T3, T3 / ntri, 1 / math.sqrt(ntri), tr4 / N**2

def random_sqfree_1mod4(lo, hi, N):
    out = set()
    while len(out) < N:
        k = int(rng.integers(lo, hi)) | 1
        if k % 4 != 1 or k in out: continue
        if all(e == 1 for e in factorint(k).values()): out.add(k)
    return sorted(out)

for P in [int(a) for a in sys.argv[1:]] or [20000, 50000, 100000]:
    pr = primes_1mod4(P); N = len(pr)
    T3, t3, sd, m4 = stats(legendre_matrix(pr))
    print('P=%d N=%d  primes:  T3 = %.0f  t3 = %.3e  null sd = %.3e  z = %+.2f   m4 = Tr L^4/N^2 = %.4f' % (P, N, T3, t3, sd, t3 / sd, m4), flush=True)
    ctrl = random_sqfree_1mod4(5, P, N)
    T3c, t3c, sdc, m4c = stats(legendre_matrix(ctrl))
    print('P=%d N=%d  control: T3 = %.0f  t3 = %.3e  null sd = %.3e  z = %+.2f   m4 = %.4f' % (P, N, T3c, t3c, sdc, t3c / sdc, m4c), flush=True)
