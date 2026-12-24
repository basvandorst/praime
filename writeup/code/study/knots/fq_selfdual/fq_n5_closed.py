# Closed form of the self-dual pair term for n = 5 (primes of degree 5) via the functional-equation recursion and elliptic-curve traces.
# For n = 5 prime: S_g(5) = 0 for deg g <= 2;  Pi(5,0) = I^2 - I, Pi(5,1) = -q I, Pi(5,2) = -(q^2 - q) I.
# deg g = 3, 4: L(u, chi_g) has the elliptic factor 1 - a u + q u^2 (plus (1-u) for d = 4), and 5 S_g(5) = -a^5 + 5 q a^3 - (5 q^2 - 1) a  (both d = 3 and 4),
#   a = -sum_c (g(c)/q) for cubic g, a = -1 - sum_c (g(c)/q) for quartic g (monic, two points at infinity).
# Pi(5,5) = (q - 1) W(2) - A(3) - A(4),  A(3) = Pi(5,3) + q Pi(5,1),  A(4) = Pi(5,4) + q Pi(5,2) + q^2 Pi(5,0),  W(2) = Pi(5,0) + Pi(5,1) + Pi(5,2) + q Pi(5,0).
import sys, itertools
from fractions import Fraction
from sympy import primerange, symbols, interpolate, factor, Poly, Rational
def legendre_table(q): 
    t = [0] * q
    for x in range(1, q): t[x * x % q] = 1
    return [0] + [1 if t[c] else -1 for c in range(1, q)]
def pi_elliptic(q, d):
    """Pi(5, d) for d = 3, 4 from traces; also returns the number of squarefree monic g of degree d."""
    L = legendre_table(q); I5 = (q ** 5 - q) // 5; tot = 0; ng = 0
    for coeffs in itertools.product(range(q), repeat=d):   # g = x^d + c_{d-1} x^{d-1} + ... + c_0
        vals = []
        for c in range(q):
            v = 1
            for co in reversed(coeffs): v = (v * c + co) % q
            vals.append(v)
        # squarefree test: gcd(g, g') = 1 via resultant is slow; use: g squarefree iff no repeated root in the algebraic closure. Use derivative gcd over F_q by Euclid on coefficient lists.
        g = list(coeffs) + [1]; gp = [(i * g[i]) % q for i in range(1, len(g))]
        def trim(a):
            while a and a[-1] == 0: a.pop()
            return a
        a, b = g[:], trim(gp[:])
        while b:
            # a mod b
            a = a[:]; inv = pow(b[-1], q - 2, q)
            while len(a) >= len(b) and a:
                if a[-1] == 0: a.pop(); continue
                cfac = a[-1] * inv % q; sh = len(a) - len(b)
                for i, bi in enumerate(b): a[sh + i] = (a[sh + i] - cfac * bi) % q
                a.pop()
            a = trim(a); a, b = b, a
        if len(a) != 1: continue   # gcd nonconstant: not squarefree
        ng += 1
        s = sum(L[v] for v in vals); aa = -s if d == 3 else -1 - s
        S5 = Fraction(-aa ** 5 + 5 * q * aa ** 3 - (5 * q * q - 1) * aa, 5)
        assert S5.denominator == 1
        tot += int(S5) ** 2 - I5
    return tot, ng
rows = []
for q in list(primerange(3, 32)):
    I = (q ** 5 - q) // 5; P0 = I * I - I; P1 = -q * I; P2 = -(q * q - q) * I
    P3, n3 = pi_elliptic(q, 3); P4, n4 = pi_elliptic(q, 4)
    assert n3 == (q - 1) * q * q and n4 == (q - 1) * q ** 3
    A3 = P3 + q * P1; A4 = P4 + q * P2 + q * q * P0; W2 = P0 + P1 + P2 + q * P0
    P5 = (q - 1) * W2 - A3 - A4
    ng5 = (q - 1) * q ** 4; ku = Fraction(P5 * q ** 5, ng5 * I * (I - 1))
    rows.append((q, P3, P4, P5, ku))
    print('q=%2d: Pi(5,3)=%d Pi(5,4)=%d Pi(5,5)=%d | kernel units %s = %.5f | f = 1 + ku = %.5f' % (q, P3, P4, P5, ku, float(ku), 1 + float(ku)), flush=True)
# polynomial fits in q on the first 8 primes, checked on the rest
x = symbols('q')
for name, idx, degmax in (('Pi(5,3)', 1, 9), ('Pi(5,4)', 2, 10), ('Pi(5,5)', 3, 11)):
    pts = [(r[0], r[idx]) for r in rows]
    for dg in range(3, degmax + 1):
        poly = interpolate(pts[:dg + 1], x)
        ok = all(poly.subs(x, r[0]) == r[idx] for r in rows)
        if ok:
            print('%s = %s   (degree %d, exact on all %d primes, %d held out)' % (name, factor(poly), dg, len(rows), len(rows) - dg - 1)); break
    else: print('%s: no polynomial of degree <= %d fits' % (name, degmax))
