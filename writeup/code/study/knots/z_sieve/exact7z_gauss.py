# Exact Z version of Theorem 7 with Gaussian weights (closed forms).
# H(s) = s - 1/2 (odd under s -> 1-s); Gamma_R(s) <-> 2 exp(-pi x^2); so
#   v(x) = inverse Mellin of Gamma_R(s)(s-1/2) = (-x d/dx - 1/2) 2e^{-pi x^2} = 2 e^{-pi x^2} (2 pi x^2 - 1/2)
#   w(x) = inverse Mellin of zeta(2s) Gamma_R(s)(s-1/2) = sum_{m>=1} v(m^2 x)
# For chi = (./N) even primitive (N squarefree, N = 1 mod 4):
#   V(y) := sum_k chi(k) v(k/y) = (1/2 pi i) int L(s,chi) Gamma_R(s)(s-1/2) y^s ds,  V(sqrt N) = (1/2 pi i) int Lambda(s)(s-1/2) ds = 0.
#   Theorem 7Z: sum_{k sqfree} chi(k) w(k/y) = sum_{h | N^infty} V(y/h^2).   At y = sqrt N the h = 1 term vanishes.
import numpy as np, sympy, math, sys
def v(x): return 2 * np.exp(-np.pi * x * x) * (2 * np.pi * x * x - 0.5)
def w(x):
    s = np.zeros_like(x)
    for m in range(1, 60): s += v(m * m * x)
    return s
def chi_arr(N, K):
    k = np.arange(1, K + 1); c = np.zeros(K, dtype=np.int64)
    tab = np.array([int(sympy.jacobi_symbol(r, N)) if math.gcd(r, N) == 1 else 0 for r in range(N)])
    return tab[k % N], k
def sqfree_mask(K):
    m = np.ones(K + 1, dtype=bool)
    for p in sympy.primerange(2, math.isqrt(K) + 1): m[p * p::p * p] = False
    return m[1:]
def V(N, y, chi, k): return float(np.sum(chi * v(k / y)))
def hs_of(N, lim=10**9):
    hs = {1}
    for p in sympy.factorint(N):
        new = set()
        for h in list(hs):
            hh = h * p
            while hh <= lim: new.add(hh); hh *= p
        hs |= new
    # products of powers of several primes: iterate once more
    for p in sympy.factorint(N):
        for h in list(hs):
            hh = h * p
            while hh <= lim: hs.add(hh); hh *= p
    return sorted(hs)
rows = []
for N in [13, 29, 37, 101, 13 * 17, 13 * 29, 13 * 2213, 13 * 2237, 17 * 4933, 5 * 13 * 17, 29 * 24413]:
    y = math.sqrt(N); K = int(6 * y) + 50; chi, k = chi_arr(N, K); sq = sqfree_mask(K)
    v0 = V(N, y, chi, k); lhs = float(np.sum((chi * w(k / y))[sq]))
    hs = hs_of(N, 10**6); rhs = sum(V(N, y / (h * h), chi, k) for h in hs if h > 1)
    small = ['p=%d: V(sqrtN/p^2)=%.5f' % (p, V(N, y / (p * p), chi, k)) for p in sympy.factorint(N)]
    print('N=%-8d %-14s V(sqrtN)=%+.1e | sqfree sum=%+.6f  sum_{h>1}V=%+.6f  diff=%.1e | %s' % (N, str(list(sympy.factorint(N))), v0, lhs, rhs, abs(lhs - rhs), '; '.join(small)), flush=True)
print('v(1) = %.6f (the trivial term k = 1 at y/h^2 = 1)' % v(1.0))
