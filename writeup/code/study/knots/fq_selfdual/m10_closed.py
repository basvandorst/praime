# Closed form of M_10 = sum over squarefree monic cubics of a^10 (q >= 5) from the weight-12 identity sum_(A,B) P_12(a) = -(q-1)(tau(q)+1) (checked cheb_test.log) and Birch's polynomials M_2..M_8.
import re
from sympy import symbols, factor, expand, Rational
q, tau = symbols('q tau')
M2 = q*(q-1)**2*(q+1); M4 = q*(q-1)*(q+1)*(2*q**2-2*q-1); M6 = q*(q-1)*(q+1)*(5*q**3-5*q**2-4*q-1); M8 = q*(q-1)*(q+1)*(14*q**4-14*q**3-14*q**2-6*q-1)
N = q*(q**2 - q)   # number of squarefree monic cubics = q * #nonsingular (A,B)
# a^10 = P_12 + 9 p a^8 - 28 p^2 a^6 + 35 p^3 a^4 - 15 p^4 a^2 + p^5 ;  sum over cubics of P_12 = q * (-(q-1)(tau+1))
M10 = expand(-q*(q-1)*(tau+1) + 9*q*M8 - 28*q**2*M6 + 35*q**3*M4 - 15*q**4*M2 + q**5*N)
print('M_10 =', factor(M10.subs(tau, 0)), ' + (', factor(M10.coeff(tau)), ') tau(q)')
def tau_list(Nn):
    cc = [0] * (Nn + 1); cc[1] = 1
    for n in range(1, Nn + 1):
        for _ in range(24):
            for k in range(Nn, n - 1, -1): cc[k] -= cc[k - n]
    return cc
TAU = tau_list(110); rows = {}
for l in open('m10_more.out'):
    m = re.match(r'(\d+) (\d+) \[(.*)\]', l)
    if m: rows[int(m.group(1))] = [int(x) for x in m.group(3).split(',')]
bad = [p for p in rows if M10.subs({q: p, tau: TAU[p]}) != rows[p][4]]
print('check on %d primes 5..97: failures %s' % (len(rows), bad))
