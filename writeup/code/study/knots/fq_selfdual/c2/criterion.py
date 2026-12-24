# Criterion: c_2 = 2  <=>  E_pairs[c_{n-1} - q c_{n-3}] = -3/q + 3/q^2 + O(q^-3) (smooth part), with Pi(n,n-1) = I(I-1) E_pairs[X].
import sympy as sp
q, tau, a16, a18, t14, t16, x = sp.symbols('q tau a16 a18 t14 t16 x')
def I(n): return (q**n - q) / n
cases = {}
cases[3] = -(q**2 - q) * I(3)
cases[5] = q * (-(q**2*(q-1)*(q+1)*(3*q**4-3*q**3+3*q**2-3*q-1) + q*(q-1)*tau) / 25)
H6 = q*(q-1) * (q**3*(q+1)*(4*q**7 - 4*q**6 + 2*q**5 - q + 1) - q**4*tau + q*a16 - 2*q*a18 - q**2*t14 + q*t16)
cases[7] = H6 / 49 - q**5 * (q - 1) * I(7)
for n, Pi in cases.items():
    sm = Pi.subs({tau: 0, a16: 0, a18: 0, t14: 0, t16: 0})
    EX = sp.cancel(sm / (I(n) * (I(n) - 1)))
    ser = sp.series(EX.subs(q, 1/x), x, 0, 5).removeO()
    ng = (q - 1) * q**(n - 2)
    eps = sp.cancel(sm / (ng * I(n)))
    eps_ser = sp.series(eps.subs(q, 1/x), x, 0, 5).removeO()
    x1 = ser.coeff(x, 1); x2 = ser.coeff(x, 2)
    print('n=%d: smooth E_pairs[X] = %s ;  x_1 = %s, x_2 = %s  -> c_2 = 5 - x_2 = %s ;  eps_{n-1} smooth = %s' % (n, ser, x1, x2, 5 - x2, eps_ser))
    # normalised second moment of tr Theta^n over H_{n-1} (smooth): E[(nS)^2] = n^2 (Pi/#g + I) and (nS)^2 = (tr^1 - tr^n)^2
    E2 = sp.cancel(n**2 * (sm / ng + I(n)) / q**n)
    print('      E_{H_%d}[(tr^1 - tr^n)^2]/q^n (smooth) = %s' % (n - 1, sp.series(E2.subs(q, 1/x), x, 0, 7).removeO()))
# Theorem 2' check for the closed forms: sum_{d<=n} Pi(n,d) = 0 is Theorem 2 itself; here the readout: f = -1/(q-1) + q^2/((q-1)(I-1)) - sum_{d=2}^{n-1} q^d eps_d/(I-1)
