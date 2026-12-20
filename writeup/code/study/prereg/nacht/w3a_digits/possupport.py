import cmath
from math import pi
from fractions import Fraction
from dirichlet import *
from roots import roots
def irrational_zeros(A):
    cnt = 0
    for r in roots(A):
        rho = 1 / r
        if abs(abs(rho) - 1) < 1e-6: continue
        x = cmath.phase(rho) / (2 * pi)
        f = Fraction(x).limit_denominator(720)
        if abs(float(f) - x) > 1e-10: cnt += 1
    return cnt
for i in range(1, 10):
    K = i + 1
    E, ms, G, D, chars = setup(K)
    sup = 0; bad = 0; badz = 0
    for c in chars:
        if not any(c): continue
        coef = sum(chi_val(c, D[u], E, ms).conjugate() * (-1) ** ((u >> i) & 1) for u in G)
        if abs(coef) < 1e-9: continue
        sup += 1
        z = irrational_zeros(L_coeffs(c, K, E, ms, G, D))
        if z: bad += 1; badz += z
    print("position %d: %d characters in support, %d with irrational zeros (%d zeros)" % (i, sup, bad, badz))
