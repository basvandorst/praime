# Exact n = 5 self-dual term, q >= 5 prime. Inputs: Birch polynomials M_2..M_8 (fits, 5-8 primes held out), M_10 derived from the weight-12 identity (m10_closed.log), Q_2k = q M_2k (checked on 16 primes, quartic_moments.out).
import re
from sympy import symbols, factor, expand, cancel, series, oo, Rational
def tau_list(N):
    cc = [0] * (N + 1); cc[1] = 1
    for n in range(1, N + 1):
        for _ in range(24):
            for k in range(N, n - 1, -1): cc[k] -= cc[k - n]
    return cc
TAU = tau_list(110); q, tau = symbols('q tau')
M = {2: q*(q-1)**2*(q+1), 4: q*(q-1)*(q+1)*(2*q**2-2*q-1), 6: q*(q-1)*(q+1)*(5*q**3-5*q**2-4*q-1), 8: q*(q-1)*(q+1)*(14*q**4-14*q**3-14*q**2-6*q-1), 10: q*(q-1)*(q+1)*(42*q**5-42*q**4-48*q**3-27*q**2-8*q-1) - q*(q-1)*tau}
Q = {k: q * v for k, v in M.items()}
I = (q**5 - q) / 5
def pi_from(mom, n_g): return expand((mom[10] - 10*q*mom[8] + (25*q**2 + 2*(5*q**2-1))*mom[6] - 10*q*(5*q**2-1)*mom[4] + (5*q**2-1)**2*mom[2]) / 25 - n_g * I)
P3 = pi_from(M, q**3 - q**2); P4 = pi_from(Q, q**4 - q**3)
P0 = I*I - I; P1 = -q*I; P2 = -(q*q - q)*I
A3 = P3 + q*P1; A4 = P4 + q*P2 + q*q*P0; W2 = P0 + P1 + P2 + q*P0; P5 = expand((q - 1)*W2 - A3 - A4)
ku = cancel(P5 * q**5 / ((q - 1) * q**4 * I * (I - 1))); f = cancel(1 + ku)
for name, e in (('Pi(5,3)', P3), ('Pi(5,4)', P4), ('Pi(5,5)', P5)):
    print('%s = %s  +  (%s) tau(q)' % (name, factor(e.subs(tau, 0)), factor(e.coeff(tau))))
print('ku(5; q) = Pi(5,5) q^5 / ((q-1) q^4 I_5 (I_5 - 1)) =', factor(ku.subs(tau, 0)), ' + (', factor(ku.coeff(tau)), ') tau(q)')
print('f(5; q) = 1 + ku =', factor(f.subs(tau, 0)), ' + (', factor(f.coeff(tau)), ') tau(q)')
print('large q: poly part of f ~', series(f.subs(tau, 0), q, oo, 4), ';  tau coefficient ~', series(f.coeff(tau), q, oo, 3))
vals = {}
for l in open('fq_n5_numpy.log'):
    m = re.match(r'q=\s*(\d+): Pi\(5,3\)=(-?\d+) Pi\(5,4\)=(-?\d+) Pi\(5,5\)=(-?\d+)', l)
    if m: vals[int(m.group(1))] = tuple(int(x) for x in m.groups()[1:])
bad = [p for p, v in vals.items() if p >= 5 and (P3.subs({q: p, tau: TAU[p]}), P4.subs({q: p, tau: TAU[p]}), P5.subs({q: p, tau: TAU[p]})) != v]
print('check against direct enumeration q = 5..47 (%d primes): failures %s' % (len([p for p in vals if p >= 5]), bad))
print('q = 3 (char 3, cubic shift unavailable): direct Pi(5,5) = %d, formula %s' % (vals[3][2], P5.subs({q: 3, tau: TAU[3]})))
for p in (5, 7, 11, 13, 47, 101, 1009):
    print('  q=%d: f = %.6f  (poly part %.6f, tau part %.6f), q f = %.4f' % (p, float(f.subs({q: p, tau: TAU[p]})) if p <= 110 else float('nan'), float(f.subs(tau, 0).subs(q, p)), float(f.coeff(tau).subs(q, p) * TAU[p]) if p <= 110 else float('nan'), p * float(f.subs(tau, 0).subs(q, p))))
