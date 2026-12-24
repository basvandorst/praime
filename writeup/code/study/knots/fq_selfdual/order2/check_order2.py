# Checks for DERIVATION.md: (A) sum_{d=0}^{n} Pi(n,d) = 0 on all exact data; (B) the readout f = -1/(q-1) + q^2/((q-1)(I-1)) - sum_{d=2}^{n-1} q^d eps_d/(I-1)
# reproduces the exact f at n = 3, 5, 7; (C) expansions of eps_d(q) (smooth parts) for n = 5, 7 and the coefficients c_j = -1 - n eps_{n-j}.
import re, sympy as sp
from fractions import Fraction as F
from sympy import symbols, Rational, series, cancel, expand, factor
# (A) numeric
tot_ok = True
for fn in ['/tmp/claude-1000/s/687288074341/scratchpad/fq_selfdual/fq_recursion_q3.log', '/tmp/claude-1000/s/687288074341/scratchpad/fq_selfdual/fq_recursion_q5.log', '/tmp/claude-1000/s/687288074341/scratchpad/fq_selfdual/fq_recursion_q7.log']:
    for l in open(fn):
        m = re.match(r'q=(\d+) n=(\d+) I_n=(\d+): Pi\(n,d\) for d=0..(\d+): \[(.*?)\]', l)
        if not m: continue
        q_, n_ = int(m.group(1)), int(m.group(2)); Pi = [int(x) for x in m.group(5).split(',')]
        s = sum(Pi[:n_ + 1]); tot_ok &= (s == 0); print('(A) q=%d n=%d: sum_{d<=n} Pi = %d %s' % (q_, n_, s, 'PASS' if s == 0 else 'FAIL'))
print('(A) all:', 'PASS' if tot_ok else 'FAIL')
# (B),(C) symbolic
q, tau, a16, a18, t14, t16, x = symbols('q tau a16 a18 t14 t16 x')
def pieces_n7():
    I = (q**7 - q) / 7
    M = {2: q*(q-1)**2*(q+1), 4: q*(q-1)*(q+1)*(2*q**2-2*q-1), 6: q*(q-1)*(q+1)*(5*q**3-5*q**2-4*q-1), 8: q*(q-1)*(q+1)*(14*q**4-14*q**3-14*q**2-6*q-1),
         10: q*(q-1)*(q+1)*(42*q**5-42*q**4-48*q**3-27*q**2-8*q-1) - q*(q-1)*tau, 12: q*(q-1)*(q+1)*(132*q**6-132*q**5-165*q**4-110*q**3-44*q**2-10*q-1) - 11*q**2*(q-1)*tau,
         14: q*(q-1)*(q+1)*(429*q**7-429*q**6-572*q**5-429*q**4-208*q**3-65*q**2-12*q-1) - 77*q**3*(q-1)*tau - q*(q-1)*a16}
    a = symbols('a'); P = a**7 - 7*q*a**5 + 14*q**2*a**3 - (7*q**3 + 1)*a; P2 = sp.Poly(expand(P**2), a)
    Pi3 = expand(sum(P2.coeff_monomial(a**(2*k)) * M[2*k] for k in range(1, 8)) / 49 - q**2*(q-1)*I)
    H7 = q*(q-1) * (q**2*(q+1)*(4*q**7 - 4*q**6 + 2*q**5 - q + 1) - q**3*tau + a16 - 2*a18 + q**2*t14 - q*t16)
    H6 = q*(q-1) * (q**3*(q+1)*(4*q**7 - 4*q**6 + 2*q**5 - q + 1) - q**4*tau + q*a16 - 2*q*a18 - q**2*t14 + q*t16)
    Pi = {0: I*I - I, 1: -q*I, 2: -(q*q - q)*I, 3: Pi3, 4: q*Pi3, 5: expand(H7/49 - q**4*(q-1)*I), 6: expand(H6/49 - q**5*(q-1)*I)}
    return 7, I, Pi
def pieces_n5():
    I = (q**5 - q) / 5
    Pi3 = -(q**2*(q-1)*(q+1)*(3*q**4 - 3*q**3 + 3*q**2 - 3*q - 1) + q*(q-1)*tau) / 25
    return 5, I, {0: I*I - I, 1: -q*I, 2: -(q*q - q)*I, 3: Pi3, 4: q*Pi3}
def pieces_n3():
    I = (q**3 - q) / 3
    return 3, I, {0: I*I - I, 1: -q*I, 2: -(q*q - q)*I}
mods = {tau: 0, a16: 0, a18: 0, t14: 0, t16: 0}
for pieces in (pieces_n3, pieces_n5, pieces_n7):
    n, I, Pi = pieces()
    Pin = -sum(Pi[d] for d in range(n))                     # Theorem 2' : Pi(n,n) = - sum_{d<n} Pi(n,d)
    f_exact = cancel(1 + Pin * q / ((q - 1) * I * (I - 1)))
    eps = {d: cancel(Pi[d] / (((q - 1) * q**(d - 1)) * I)) for d in range(2, n)}
    f_read = cancel(-1/(q-1) + q**2/((q-1)*(I-1)) - sum(q**d * eps[d] for d in range(2, n)) / (I - 1))
    print('n=%d: readout formula == exact f: %s' % (n, sp.simplify(f_read - f_exact) == 0))
    fs = f_exact.subs(mods).subs(q, 1/x); print('   smooth f(%d;q) = %s' % (n, series(sp.simplify(fs), x, 0, 6)))
    for d in range(2, n):
        es = eps[d].subs(mods).subs(q, 1/x); print('   eps_%d (smooth) = %s' % (d, series(sp.simplify(es), x, 0, 4)))
    # coefficient readout: c_j = coefficient of x^j in -1/(q-1) - n sum_d eps_d q^{d-n} (I/(I-1) ignored): compare
    approx = (-x/(1-x) - n * sum(eps[d].subs(mods).subs(q, 1/x) * x**(n - d) for d in range(2, n)))
    print('   approx (drop q^2/((q-1)(I-1)) and I/(I-1)):', series(sp.simplify(approx), x, 0, 6))
