# m = 1, 2: closed-form element counts F_n(c) -> irreducible counts I_n(c) by the divisor recursion; vs enumeration.
import sys, itertools, cmath
from collections import Counter
from lib import *
q = int(sys.argv[1]); nmax = int(sys.argv[2])
def eta(v):  # quadratic character of F_q (q odd prime)
    v %= q
    return 0 if v == 0 else (1 if pow(v, (q-1)//2, q) == 1 else -1)
def Nquad(k, epsD, v):   # solutions of a nondegenerate quadratic form in k variables with disc class epsD (=eta(Delta)), value v
    if k == 0: return 1 if v % q == 0 else 0
    if k % 2: return q**(k-1) + q**((k-1)//2) * eta((-1)**((k-1)//2) * v) * epsD
    nu = q-1 if v % q == 0 else -1
    return q**(k-1) + nu * q**((k-2)//2) * eta((-1)**(k//2)) * epsD
def F2(n, c):            # #{a in F_(q^n): charpoly = x^n + c1 x^(n-1) + c2 x^(n-2) + ...}
    c1, c2 = c
    if q == 2:
        j = (c1 + 2*c2) % 4; S = -(-1-1j)**n
        return round(2**(n-2) + 0.5*(S * (1j)**(-j)).real)
    s = (c1*c1 - 2*c2) % q                      # Tr(a^2)
    if n % q:
        v = (s - c1*c1*pow(n, -1, q)) % q
        return Nquad(n-1, (-1)**(n-1) * eta(n), v)
    if c1 % q: return q**(n-2)
    return q * Nquad(n-2, eta(-1) * (-1)**(n-1), s)
def F1(n, c): return q**(n-1)
def irred_table(n, m, F):  # I_d(c) for d | n, recursively; cost q^m * (#divisors)^2
    T = {}
    for d in [d for d in range(1, n+1) if n % d == 0]:
        t = {}
        for c in itertools.product(range(q), repeat=m): t[c] = F(d, c)
        for e in [e for e in range(1, d) if d % e == 0]:
            for c, cnt in T[e].items():
                if cnt: t[cls_pow(c, d//e, q)] -= e*cnt
        for c in t:
            assert t[c] % d == 0 and t[c] >= 0, (d, c, t[c]); t[c] //= d
        T[d] = t
    return T[n]
irr = irreducibles(q, nmax)
bad = 0; checks = 0
for m, F in ((1, F1), (2, F2)):
    for n in range(max(m,1), nmax+1):
        true = Counter(cls(f, m) for f in irr[n])
        pred = irred_table(n, m, F)
        for c in itertools.product(range(q), repeat=m):
            checks += 1
            if true[c] != pred[c]: bad += 1; print("FAIL", q, n, m, c, true[c], pred[c])
print("q=%d n<=%d  m=1,2 closed forms: %d class counts checked, %d failures" % (q, nmax, checks, bad))
