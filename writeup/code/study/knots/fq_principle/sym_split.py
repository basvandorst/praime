# Split the exact closed forms (Corollary n=3, Theorem 3 n=5, Theorem 5 n=7) into the two-input (FE + Haar USp) prediction and a residual.
import sympy as sp
q, tau, a18 = sp.symbols('q tau a18')
def In(n): return (q**n - q) / n
def ng(d): return (q - 1) * q**(d - 1)
def D(n, d):
    c = 1 if d == n else 0          # c(d-n) for d <= n: only d = n contributes (c(0) = 1); d < n: 0
    return ng(d) * In(n) - In(n) * c
def pred(n, d, Mnn, Mn1, M11):
    return ng(d) / n**2 * (q**n * Mnn - 2 * q**sp.Rational(n + 1, 2) * Mn1 + q * M11) - D(n, d)
def ku(n, d, X): return sp.simplify(X * q**n / (ng(d) * In(n) * (In(n) - 1)))
cases = {
 ('Cor n=3', 3, 3): (In(3) * (q**2 + 1 - In(3)), (2, -1, 1)),
 ('Thm3 Pi(5,3)', 5, 3): (-(q**2 * (q - 1) * (q + 1) * (3*q**4 - 3*q**3 + 3*q**2 - 3*q - 1) + q * (q - 1) * tau) / 25, (2, 0, 1)),
 ('Thm3 Pi(5,5)', 5, 5): (-q * (q - 1) * (q + 1) * ((q**7 - 3*q**6 + q**5 - 5*q**4 - q**3 - 6*q**2 - 5) - tau) / 25, (4, -1, 1)),
 ('Thm5 Pi(7,7)', 7, 7): ((-q**14 + 3*q**13 + 4*q**11 - 2*q**10 + 4*q**8 + q**7 - q**5 - q**4 - 7*q + (q**6 - q**4) * tau + 2*q*(q**2 - 1) * a18) / 49, (6, -1, 1)),
}
x = sp.symbols('x')  # x = 1/q
for (name, n, d), (exact, (Mnn, Mn1, M11)) in cases.items():
    P = pred(n, d, Mnn, Mn1, M11)
    R = sp.simplify(exact - P)
    kuR = ku(n, d, R); kuE = ku(n, d, exact); kuP = ku(n, d, P)
    ser = lambda e: sp.series(sp.simplify(e.subs(q, 1 / x)), x, 0, 5).removeO()
    print('==', name, '(n=%d, d=%d)' % (n, d))
    print('  exact ku  =', sp.factor(kuE))
    print('  Haar ku   =', sp.factor(kuP), ' series:', ser(kuP))
    print('  resid ku  =', sp.factor(kuR))
    print('  resid ku series in 1/q:', sp.expand(ser(kuR)))
    rational_part = kuR.subs({tau: 0, a18: 0})
    print('  resid rational-part series:', sp.expand(ser(rational_part)), ' | modular part:', sp.factor(kuR - rational_part))
    for qq in (3, 5, 7, 11):
        print('   q=%d: exact ku=%.5f Haar ku=%.5f resid=%.5f (tau, a18 symbolic left in)' % (qq, float(kuE.subs({q: qq, tau: 0, a18: 0})), float(kuP.subs(q, qq)), float(kuR.subs({q: qq, tau: 0, a18: 0}))))
