"""d = 2n - 4 for prime n >= 7: off = C(2n-4) - q C(2n-6), C*(2n-4) = q^(n-3) C*(2), C*(2n-5) = q^(n-4) C*(3),
C*(2n-6) = q^(n-5) C*(4), C*(2n-7) = q^(n-6) C*(5);  W_5 = W_5^sf + q W_3^sf + q^2 W_1,
W_5^sf = H_n / n^2 - I q^4 (q-1),  W_3^sf = W_3 - q W_1,  H_n = sum over squarefree quintics of (s_n - s_1)^2.
W_3 = -q^3 I + Ssum/n^2 as in general_theorem.py (genus-1 family sums with Hecke traces), W_4 = q(W_3 + W_2 - q W_1).
D = I A(2n-4), A(2n-4) = q^(2n-4) - q^(2n-5) - q^(n-4) + q^(n-5).
Output: 1 - V'(q; n, 2n-4) as [genus-1 part] + [H_n part]; numeric check at (q, n) = (3, 7): V' = 24525/28418 with H_7(3) = 1143072.
"""
from sympy import symbols, cancel, together, fraction, factor, expand, simplify, Rational
q, n, H = symbols('q n H', positive=True)
S2n2, S2n, Sn3, Sn1, Snm1 = symbols('S_{2n+2} S_{2n} S_{n+3} S_{n+1} S_{n-1}')
I = (q**n - q) / n
W0 = I * (I - 1); W1 = -q * I; W2 = q * W0 + (q - 1) * W1
def A(Sk2, Sk): return q * (q - 1) * (q - 1 - Sk2 + q * Sk)
A2 = -q * (q - 1) * (1 + q**2); cnt = q**2 * (q - 1)
Ssum = A(S2n2, S2n) - 2 * A(Sn3, Sn1) - 2 * q * A(Sn1, Snm1) + A2 + (2 * q**n + 2 * q) * cnt
W3 = -q**3 * I + Ssum / n**2
W4 = q * (W3 + W2 - q * W1)
W5 = (H / n**2 - I * q**4 * (q - 1)) + q * (W3 - q * W1) + q**2 * W1
C = {0: W0}
for i, W in enumerate([W1, W2, W3, W4, W5], 1): C[i] = C[i - 1] + W
Cs = {2*n-4: q**(n-3) * C[2], 2*n-5: q**(n-4) * C[3], 2*n-6: q**(n-5) * C[4], 2*n-7: q**(n-6) * C[5]}
off = (Cs[2*n-4] - Cs[2*n-5]) - q * (Cs[2*n-6] - Cs[2*n-7])
D = I * (q**(2*n-4) - q**(2*n-5) - q**(n-4) + q**(n-5))
E = cancel(together(-off / D))
E0 = E.subs(H, 0); EH = cancel(E - E0)
print('1 - V\'(q; n, 2n-4) = [H-free part] + [H part]')
num, den = fraction(cancel(E0)); print('  H-free part: (', factor(expand(num)), ') / (', factor(den), ')')
num, den = fraction(cancel(EH)); print('  H part:      (', factor(expand(num)), ') / (', factor(den), ')')
# check at q = 3, n = 7 with the traces tau(3) = 252, a16(3) = -3348, S_10 = S_8 = S_6 = 0 (S_{2n+2} = S_16, S_{2n} = S_14 = 0, S_{n+3} = S_10 = 0, S_{n-1} = S_6 = 0)
v = E.subs({q: 3, n: 7, H: 1143072, S2n2: -3348, S2n: 0, Sn3: 0, Sn1: 0, Snm1: 0})
print('q = 3, n = 7, d = 10:  V\' = ', 1 - v, ' = %.7f;  exact table 24525/28418 = %.7f  %s' % (float(1 - v), 24525 / 28418, 'PASS' if simplify(1 - v - Rational(24525, 28418)) == 0 else 'FAIL'))
