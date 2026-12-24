# Exact closed form of Pi(7,7) via Theorem 2, cubic moments M_2..M_14 (Birch + tau + a16) and the genus-2 sums H_7 (Result F) and H6_7 (Result I).
import json, sympy as sp
from sympy import Rational, symbols, expand, factor, series, Poly
q, tau, a16, a18, t14, t16 = symbols('q tau a16 a18 t14 t16')
pt = json.load(open('/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/pari_traces.json'))['traces']
def tr(k, lab, p): return int(pt[str(k)][lab][str(p)])
I = (q**7 - q) / 7
M = {2: q*(q-1)**2*(q+1), 4: q*(q-1)*(q+1)*(2*q**2-2*q-1), 6: q*(q-1)*(q+1)*(5*q**3-5*q**2-4*q-1), 8: q*(q-1)*(q+1)*(14*q**4-14*q**3-14*q**2-6*q-1),
     10: q*(q-1)*(q+1)*(42*q**5-42*q**4-48*q**3-27*q**2-8*q-1) - q*(q-1)*tau,
     12: q*(q-1)*(q+1)*(132*q**6-132*q**5-165*q**4-110*q**3-44*q**2-10*q-1) - 11*q**2*(q-1)*tau,
     14: q*(q-1)*(q+1)*(429*q**7-429*q**6-572*q**5-429*q**4-208*q**3-65*q**2-12*q-1) - 77*q**3*(q-1)*tau - q*(q-1)*a16}
a = symbols('a'); P = a**7 - 7*q*a**5 + 14*q**2*a**3 - (7*q**3 + 1)*a; P2 = Poly(expand(P**2), a)
Pi3 = expand(sum(P2.coeff_monomial(a**(2*k)) * M[2*k] for k in range(1, 8)) / 49 - q**2*(q-1)*I)
Pi4 = q * Pi3
H7 = q*(q-1) * (q**2*(q+1)*(4*q**7 - 4*q**6 + 2*q**5 - q + 1) - q**3*tau + a16 - 2*a18 + q**2*t14 - q*t16)
H6 = q*(q-1) * (q**3*(q+1)*(4*q**7 - 4*q**6 + 2*q**5 - q + 1) - q**4*tau + q*a16 - 2*q*a18 - q**2*t14 + q*t16)
Pi5 = expand(H7 / 49 - q**4*(q-1)*I); Pi6 = expand(H6 / 49 - q**5*(q-1)*I)
Pi = {0: I*I - I, 1: -q*I, 2: -(q*q - q)*I, 3: Pi3, 4: Pi4, 5: Pi5, 6: Pi6}
A = lambda d: sum(q**i * Pi[d - 2*i] for i in range(0, d // 2 + 1))
W = lambda j: sum(A(d) for d in range(0, j + 1))
Pi7 = expand((q - 1) * W(4) - A(5) - A(6))
print('Pi(7,7) =', sp.collect(Pi7, [tau, a16, a18, t14, t16]))
ku = sp.cancel(Pi7 * q / ((q - 1) * I * (I - 1))); f = sp.cancel(1 + ku)
print('f(7;q) = 1 + ku =', factor(f))
# checks against point-count values
known = {3: (-3600, -27216, -64368, 11760), 5: (-818400, -11743200, -57852000, -49749840), 7: (-27125280, -751216032, -5112876384, -7754074848), 11: (-2452282800, -170915065200, -1913760248400, -5635545513840), 13: (-12379966560, -1337605996896, -17341574616288, -61500562783920), 17: (-202752760320, -33162483128832, -567814239926784, -2831638617471168)}
ok = True
for p, (k3, k5, k6, k7) in known.items():
    sub = {q: p, tau: tr(12, 'G1', p), a16: tr(16, 'G1', p), a18: tr(18, 'G1', p), t14: tr(14, 'G2new_plus', p), t16: tr(16, 'G2new_plus', p)}
    v = [int(Pi3.subs(sub)), int(Pi5.subs(sub)), int(Pi6.subs(sub)), int(Pi7.subs(sub))]
    r = (v == [k3, k5, k6, k7]); ok &= r
    print('q=%d: Pi(7,3) %d %s | Pi(7,5) %d %s | Pi(7,6) %d %s | Pi(7,7) %d %s | f = %.6f' % (p, v[0], v[0]==k3, v[1], v[1]==k5, v[2], v[2]==k6, v[3], v[3]==k7, float(f.subs(sub))))
print('ALL SIX PRIMES PASS' if ok else 'FAIL')
# 1/q expansion of the smooth part and the modular terms (Hecke traces of weight k are O(q^{(k-1)/2}))
x = symbols('x')  # x = 1/q
fs = f.subs({tau: 0, a16: 0, a18: 0, t14: 0, t16: 0}).subs(q, 1/x)
print('smooth part of f in 1/q:', series(sp.simplify(fs), x, 0, 6))
for name, s in ((tau, 'tau'), (a16, 'a16'), (a18, 'a18'), (t14, 't14+'), (t16, 't16+')):
    c = sp.cancel(sp.diff(f, name)); lead = series(sp.simplify(c.subs(q, 1/x)), x, 0, 14).removeO()
    print('coefficient of %s in f: %s  ~ leading %s' % (s, factor(c), sp.LT(sp.expand(lead), x) if lead != 0 else 0))
# values for q = 19..113 (prediction table)
print('q  f  q*f  [q^2 (f - 2/q - 2/q^2)]')
for p in [19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113]:
    sub = {q: p, tau: tr(12, 'G1', p), a16: tr(16, 'G1', p), a18: tr(18, 'G1', p), t14: tr(14, 'G2new_plus', p), t16: tr(16, 'G2new_plus', p)}
    fv = float(f.subs(sub)); print(p, '%.6f' % fv, '%.4f' % (p * fv), '%+.3f' % (p * p * (fv - 2 / p - 2 / p**2)))
