# Vectorised version of fq_n5_closed.py: Pi(5,3), Pi(5,4) from elliptic traces over all squarefree monic cubics/quartics (discriminant test), Pi(5,5) by the FE recursion; many q.
import sys, numpy as np
from fractions import Fraction
from sympy import primerange, symbols, discriminant, Poly, lambdify
X, b, c, d, e = symbols('x b c d e')
D3 = lambdify((b, c, d), discriminant(Poly(X**3 + b*X**2 + c*X + d, X)), 'numpy'); D4 = lambdify((b, c, d, e), discriminant(Poly(X**4 + b*X**3 + c*X**2 + d*X + e, X)), 'numpy')
def family(q, deg):
    grids = np.meshgrid(*([np.arange(q, dtype=np.int64)] * deg), indexing='ij'); co = [g.ravel() for g in grids]   # co[0] = x^{deg-1} coeff ... co[-1] = const
    disc = (D3(*co) if deg == 3 else D4(*co)) % q; sf = disc != 0
    co = [x[sf] for x in co]; n = co[0].size
    Lt = np.zeros(q, dtype=np.int64); Lt[(np.arange(1, q) ** 2) % q] = 1; Lt = np.where(np.arange(q) == 0, 0, 2 * Lt - 1)
    s = np.zeros(n, dtype=np.int64)
    for cc in range(q):
        v = np.ones(n, dtype=np.int64)
        for x in co: v = (v * cc + x) % q
        s += Lt[v]
    return s, n
qs = [int(a) for a in sys.argv[1:]] or list(primerange(3, 48))
for q in qs:
    I = (q ** 5 - q) // 5; P0 = I * I - I; P1 = -q * I; P2 = -(q * q - q) * I
    res = {}
    for deg in (3, 4):
        s, n = family(q, deg); a = (-s if deg == 3 else -1 - s).astype(object)
        S5 = [Fraction(int(-x ** 5 + 5 * q * x ** 3 - (5 * q * q - 1) * x), 5) for x in a]
        assert all(v.denominator == 1 for v in S5) and n == (q - 1) * q ** (deg - 1)
        res[deg] = sum(int(v) ** 2 for v in S5) - n * I
    P3, P4 = res[3], res[4]; A3 = P3 + q * P1; A4 = P4 + q * P2 + q * q * P0; W2 = P0 + P1 + P2 + q * P0; P5 = (q - 1) * W2 - A3 - A4
    ng5 = (q - 1) * q ** 4; ku = Fraction(P5 * q ** 5, ng5 * I * (I - 1))
    print('q=%2d: Pi(5,3)=%d Pi(5,4)=%d Pi(5,5)=%d | kernel units %.6f | f = %.6f | q*f = %.4f' % (q, P3, P4, P5, float(ku), 1 + float(ku), q * (1 + float(ku))), flush=True)
