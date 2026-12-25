# (D1) check for the mod-4 detector f = 2^omega and for a mod-9 detector with m = (3, 0, m_3,...):
# f(n) = 0 mod M unless n is a prime power; f(p) a non-unit nonzero.
from sympy import factorint
def f_local_from_m(ms, K, M):
    # coefficients f(p^k), k <= K, from prod (1-T^e)^(-m_e), reduced mod M
    from math import comb
    F = [1]+[0]*K
    for e, m in enumerate(ms, 1):
        c = [0]*(K+1)
        if m >= 0:
            j = 0
            while e*j <= K: c[e*j] = comb(m+j-1, j) if m > 0 else (1 if j == 0 else 0); j += 1
        else:
            j = 0
            while e*j <= K and j <= -m: c[e*j] = (-1)**j*comb(-m, j); j += 1
        G = [0]*(K+1)
        for i, x in enumerate(F):
            for jj in range(K+1-i): G[i+jj] += x*c[jj]
        F = G
    return [x % M for x in F]
N = 10**4
for M, ms in ((4, (2, -1)), (9, (3, 0, 2)), (9, (-3, 0, -2))):
    loc = f_local_from_m(ms, 20, M)
    bad = 0; primes_ok = True
    for n in range(2, N+1):
        fa = factorint(n)
        v = 1
        for p, k in fa.items(): v = v*loc[k] % M
        if len(fa) >= 2 and v != 0: bad += 1
        if len(fa) == 1 and list(fa.values())[0] == 1 and v == 0: primes_ok = False
    print(f"M={M} m={ms}: local coeffs mod M {loc[:6]}; non-prime-powers with f!=0: {bad}; f(p)!=0 for all primes: {primes_ok}")
