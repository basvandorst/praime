"""d = 2n - 5 for prime n >= 7 (sextic conductors enter): identity (1) with W_0..W_6,
W_6 = W_6^sf + q W_4^sf + q^2 W_2^sf + q^3 W_0,  W_6^sf = H6_n/n^2 - I q^5 (q-1)  (n T_r = -(s_n - s_1) for squarefree sextics r, checked at q = 3, n = 7),
W_4^sf = W_4 - q(q-1) W_1 - q^2 W_0,  W_2^sf = (q-1) W_1;  the rest as in general_2n4.py.
off = (C*(2n-5) - C*(2n-6)) - q (C*(2n-7) - C*(2n-8)), C*(2n-5) = q^(n-4) C(3), ..., C*(2n-8) = q^(n-7) C(6);  D = I A(2n-5).
Check at (q, n) = (3, 7): H_7 = 1143072, H6_7 = 4275936 -> V'(3;7,9) = 24885/28418 (exact table, dual_q3_678.log)."""
from sympy import symbols, cancel, together, fraction, factor, expand, simplify, Rational
q, n, H, H6 = symbols('q n H H6', positive=True)
S2n2, S2n, Sn3, Sn1, Snm1 = symbols('S_{2n+2} S_{2n} S_{n+3} S_{n+1} S_{n-1}')
I = (q**n - q) / n
W0 = I * (I - 1); W1 = -q * I; W2 = q * W0 + (q - 1) * W1
def A(Sk2, Sk): return q * (q - 1) * (q - 1 - Sk2 + q * Sk)
A2 = -q * (q - 1) * (1 + q**2); cnt = q**2 * (q - 1)
Ssum = A(S2n2, S2n) - 2 * A(Sn3, Sn1) - 2 * q * A(Sn1, Snm1) + A2 + (2 * q**n + 2 * q) * cnt
W3 = -q**3 * I + Ssum / n**2
W4 = q * (W3 + W2 - q * W1)
W5 = (H / n**2 - I * q**4 * (q - 1)) + q * (W3 - q * W1) + q**2 * W1
W6 = (H6 / n**2 - I * q**5 * (q - 1)) + q * (W4 - q * (q - 1) * W1 - q**2 * W0) + q**2 * (q - 1) * W1 + q**3 * W0
C = {0: W0}
for i, W in enumerate([W1, W2, W3, W4, W5, W6], 1): C[i] = C[i - 1] + W
Cs = {2*n-5: q**(n-4) * C[3], 2*n-6: q**(n-5) * C[4], 2*n-7: q**(n-6) * C[5], 2*n-8: q**(n-7) * C[6]}
off = (Cs[2*n-5] - Cs[2*n-6]) - q * (Cs[2*n-7] - Cs[2*n-8])
D = I * (q**(2*n-5) - q**(2*n-6) - q**(n-5) + q**(n-6))
E = cancel(together(-off / D))
E0 = E.subs({H: 0, H6: 0}); EH = cancel(E.subs(H6, 0) - E0); EH6 = cancel(E.subs(H, 0) - E0)
print("1 - V'(q; n, 2n-5) = [H-free part] + [H part] + [H6 part]")
for name, ex in (('H-free', E0), ('H', EH), ('H6', EH6)):
    num, den = fraction(cancel(ex)); print('  %s part: (' % name, factor(expand(num)), ') / (', factor(den), ')')
v = E.subs({q: 3, n: 7, H: 1143072, H6: 4275936, S2n2: -3348, S2n: 0, Sn3: 0, Sn1: 0, Snm1: 0})
print("q = 3, n = 7, d = 9:  V' =", 1 - v, ' exact table 24885/28418:', 'PASS' if simplify(1 - v - Rational(24885, 28418)) == 0 else 'FAIL')
