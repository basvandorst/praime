"""V'(q; 5, 8): closed form in q and tau(q).
Identity (1) at n = 5, d = 8:  off = C(8) - q C(6),  C(j) = C*(j) - C*(j-1),  C*(j) = sum_{i<=j} W_i (j <= 4),
C*(8-j) = q^(4-j) C*(j).  W_0 = I(I-1), W_1 = -q I (odd n: T_a = 0), W_2 = q W_0 + (q-1) W_1 (proved),
W_3 = -q^3 I + (1/25) sum_{sqfree cubic h} (a_5(h) - a_1(h))^2  (trace formula, checked),
a_5 = a^5 - 5q a^3 + 5q^2 a,  moments M_{2k} = q(q-1) P_{2k}(q) with (Birch; fitted exactly on primes 3..23, checked 29, 31)
P_2 = q^2 - 1, P_4 = 2q^3 - 3q - 1, P_6 = 5q^4 - 9q^2 - 5q - 1, P_8 = 14 q^5 - 28 q^3 - 20 q^2 - 7q - 1,
P_10 = 42 q^6 - 90 q^4 - 75 q^3 - 35 q^2 - 9 q - 1 - tau(q).
D = I A(8), A(8) = q^8 - q^7 - q^3 + q^2,  I = (q^5 - q)/5.
"""
from sympy import symbols, Rational, simplify, factor, expand, together, fraction, Poly
q, tau = symbols('q tau')
I = (q**5 - q) / 5
W0 = I * (I - 1); W1 = -q * I; W2 = q * W0 + (q - 1) * W1
P = {2: q**2 - 1, 4: 2*q**3 - 3*q - 1, 6: 5*q**4 - 9*q**2 - 5*q - 1, 8: 14*q**5 - 28*q**3 - 20*q**2 - 7*q - 1,
     10: 42*q**6 - 90*q**4 - 75*q**3 - 35*q**2 - 9*q - 1 - tau}
M = {k: q * (q - 1) * P[k] for k in P}
# (a_5 - a)^2 = a^10 - 10q a^8 + (35q^2 - 2) a^6 - 10q(5q^2 - 1) a^4 + (5q^2 - 1)^2 a^2
S = M[10] - 10*q*M[8] + (35*q**2 - 2)*M[6] - 10*q*(5*q**2 - 1)*M[4] + (5*q**2 - 1)**2 * M[2]
W3 = -q**3 * I + S / 25
Cs = {0: W0, 1: W0 + W1, 2: W0 + W1 + W2, 3: W0 + W1 + W2 + W3}
def Cstar(j): return Cs[j] if j <= 4 else q**(j - 4) * Cs[8 - j]
Cs[4] = None
def C(j): return Cstar(j) - Cstar(j - 1)
off = expand(C(8) - q * C(6))
A8 = q**8 - q**7 - q**3 + q**2
D = I * A8
Vp = together(1 + off / D)
print("V'(q; 5, 8) = 1 + off/D with")
print("  off =", factor(off))
print("  D   =", factor(D))
num, den = fraction(together(Vp))
print("  V'  =", factor(num), "/", factor(den))
print("  1 - V' =", factor(together(1 - Vp)))
for qq, tt, known in [(3, 252, Rational(9, 11)), (5, 4830, Rational(32623, 40612))]:
    v = Vp.subs({q: qq, tau: tt})
    print('q = %d: formula %s = %.6f, exact enumeration %s  %s' % (qq, v, float(v), known, 'PASS' if simplify(v - known) == 0 else 'FAIL'))
print('q = 7 (tau = -16744): formula predicts', Vp.subs({q: 7, tau: -16744}), '=', float(Vp.subs({q: 7, tau: -16744})))
print('q = 11 (tau = 534612): formula predicts', float(Vp.subs({q: 11, tau: 534612})))
print('without the tau term at q = 7:', float(Vp.subs({q: 7, tau: 0})))
# also d = 2n - 1 = 9 as a consistency check of the machinery: should give 1 - (I-1)/(q^5-1)
off9 = expand(C(9) - q * C(7)) if False else None
