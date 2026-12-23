"""d = 2n - 3 for prime n >= 5: off = C(2n-3) - q C(2n-5), with C*(2n-3) = q^(n-2) C*(1), C*(2n-4) = q^(n-3) C*(2),
C*(2n-5) = q^(n-4) C*(3), C*(2n-6) = q^(n-5) C*(4)  (2n-6 >= n-1 for n >= 5; C*(j) = W_0 + .. + W_j for j <= n-1).
W_4 = -q^4 I + (1/n^2) sum_{sqfree quartic} (b_n - b_1)^2 (non-squarefree quartics have T = 0 for odd n),
quartic family sums B_m = q A_m (quartic_family.py).  D = I A(2n-3), A(2n-3) = q^(2n-3) - q^(2n-4) - q^(n-3) + q^(n-4).
Prediction to test: 1 - V'(q; n, 2n-3) equals the d = 2n-2 value (observed equality in the exact tables).
"""
from sympy import symbols, simplify, factor, together, fraction, expand, cancel
q, n = symbols('q n', positive=True)
S2n2, S2n, Sn3, Sn1, Snm1 = symbols('S_{2n+2} S_{2n} S_{n+3} S_{n+1} S_{n-1}')
I = (q**n - q) / n
W0 = I * (I - 1); W1 = -q * I; W2 = q * W0 + (q - 1) * W1
def A(Sk2, Sk): return q * (q - 1) * (q - 1 - Sk2 + q * Sk)
A2 = -q * (q - 1) * (1 + q**2); cnt = q**2 * (q - 1)
Ssum = A(S2n2, S2n) - 2 * A(Sn3, Sn1) - 2 * q * A(Sn1, Snm1) + A2 + (2 * q**n + 2 * q) * cnt
W3 = -q**3 * I + Ssum / n**2
W4 = q * W3 + q * W2 - q**2 * W1   # proved relation (w4_relation.py): h = s^2 r has T_h = T_r; quartic family = q * cubic family
C1 = W0 + W1; C2 = C1 + W2; C3 = C2 + W3; C4 = C3 + W4
Cs = {2*n-3: q**(n-2) * C1, 2*n-4: q**(n-3) * C2, 2*n-5: q**(n-4) * C3, 2*n-6: q**(n-5) * C4}
off = (Cs[2*n-3] - Cs[2*n-4]) - q * (Cs[2*n-5] - Cs[2*n-6])
D = I * (q**(2*n-3) - q**(2*n-4) - q**(n-3) + q**(n-4))
E = cancel(together(-off / D))
target = (q**(2*n-1) - 2*q**(n+1) - 2*q**n - n*q**(n-1) + q**2 + n + S2n2 - q*S2n - 2*Sn3 + 2*q**2*Snm1) / (n * (q**(n-1) - 1) * (q**n - 1))
num, den = fraction(E)
print("1 - V'(q; n, 2n-3) =", factor(expand(num)), '/', factor(den))
print('difference from the d = 2n-2 formula:', simplify(E - target))
