"""General prime n >= 5, d = 2n - 2, with the family sums  A_m = q(q-1)[q - 1 - S_{m+2} + q S_m]  (even m >= 4),
A_2 = -q(q-1)(1 + q^2),  #cubics = q^2(q-1),  S_k = Tr(T_q | S_k(SL_2(Z))) as symbols.
(a_n - a_1)^2 = a_{2n} - 2 a_{n+1} - 2q a_{n-1} + a_2 + 2q^n + 2q   (a_j a_k = a_{j+k} + q^k a_{j-k}, a_1^2 = a_2 + 2q).
Output: 1 - V'(q; n, 2n-2) in closed form, and its specialisations n = 5, 7 against n7_theorem.py.
"""
from sympy import symbols, simplify, factor, together, fraction, expand, cancel, Symbol
q, n = symbols('q n', positive=True)
S2n2, S2n, Sn3, Sn1, Snm1 = symbols('S_{2n+2} S_{2n} S_{n+3} S_{n+1} S_{n-1}')
I = (q**n - q) / n
W0 = I * (I - 1); W1 = -q * I; W2 = q * W0 + (q - 1) * W1
def A(Sk2, Sk): return q * (q - 1) * (q - 1 - Sk2 + q * Sk)
A2 = -q * (q - 1) * (1 + q**2); cnt = q**2 * (q - 1)
Ssum = A(S2n2, S2n) - 2 * A(Sn3, Sn1) - 2 * q * A(Sn1, Snm1) + A2 + (2 * q**n + 2 * q) * cnt
W3 = -q**3 * I + Ssum / n**2
off = q**(n-1) * W0 - q**(n-2) * (W0 + W1) - q**(n-2) * (W0 + W1 + W2) + q**(n-3) * (W0 + W1 + W2 + W3)
D = I * (q**(2*n-2) - q**(2*n-3) - q**(n-2) + q**(n-3))
E = cancel(together(-off / D))
num, den = fraction(E)
print('1 - V\'(q; n, 2n-2) numerator:  ', factor(expand(num)))
print('                     denominator:', factor(den))
c = expand(num).coeff(S2n2), expand(num).coeff(S2n), expand(num).coeff(Sn3), expand(num).coeff(Sn1), expand(num).coeff(Snm1)
print('coefficients of S_{2n+2}, S_{2n}, S_{n+3}, S_{n+1}, S_{n-1} in the numerator:', c)
print('numerator without traces:', factor(expand(num).subs({S2n2: 0, S2n: 0, Sn3: 0, Sn1: 0, Snm1: 0})))
# conjectured form
target = (q**(2*n-1) - 2*q**(n+1) - 2*q**n - n*q**(n-1) + q**2 + n + S2n2 - q*S2n - 2*Sn3 + 2*q**2*Snm1) / (n * (q**(n-1) - 1) * (q**n - 1))
print('difference from the conjectured closed form:', simplify(E - target))
