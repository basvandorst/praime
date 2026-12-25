# F_L(c) via factoring: ND_L(c) = #{C deg L : deg(G_c mod C) < k} = sum over R of degree < k of #{degree-L divisors of G_c - R}.
# The q^k = h polynomials G_c - R are exactly the window elements: this route enumerates the window and factors each.
import sys, time, itertools, random
from sympy import Poly, symbols, factor_list, GF
x = symbols('x')
sys.path.insert(0, '/tmp/claude-1000/s/369893850648/scratchpad/gapH9')
from closed import ND, polymod
from core import all_monic_coeffs

def divisors_of_degree(fl, L, q):
    """fl: list of (poly, e); count monic divisors of degree L."""
    counts = {0: 1}
    for p, e in fl:
        d = p.degree(); new = {}
        for deg, c in counts.items():
            for t in range(e+1):
                if deg + t*d <= L: new[deg+t*d] = new.get(deg+t*d, 0) + c
        counts = new
    return counts.get(L, 0)

def ND_factor(G, q, L, k):
    n = len(G) - 1; cnt = 0
    for R in itertools.product(range(q), repeat=k):
        coeffs = list(G)
        for i in range(k): coeffs[i] = (coeffs[i] - R[i]) % q
        P = Poly(list(reversed(coeffs)), x, modulus=q)
        _, fl = P.factor_list()
        cnt += divisors_of_degree(fl, L, q)
    return cnt

random.seed(1)
print("q  n  m  k  L |  h=q^k  q^L  q^m | ND_factor  ND_enum  agree | t_factor  t_enum")
for (q, n, m) in [(2,10,7),(2,12,8),(2,12,9),(2,14,10),(2,14,11),(3,10,7),(3,10,8),(3,12,9)]:
    k = n - m
    for L in [k+1, min(k+2, n//2)]:
        if L > n//2: continue
        G = [0]*(n+1); G[n] = 1
        for i in range(k, n): G[i] = random.randrange(q)
        t0 = time.time(); a = ND_factor(G, q, L, k); t1 = time.time()
        b = ND(G, q, L, k) if q**L <= 3**9 else None; t2 = time.time()
        print("%d %2d %2d %2d %2d | %6d %6d %7d | %8d %8s %5s | %.3f  %s" % (q, n, m, k, L, q**k, q**L, q**m, a, b, (a == b) if b is not None else "-", t1-t0, ("%.3f" % (t2-t1)) if b is not None else "skip"), flush=True)
