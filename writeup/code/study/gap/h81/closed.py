import sympy as sp
e, d, t, mu, lam = sp.symbols('e delta t mu lambda', positive=True)
# P(e) closed form
f = (sp.sqrt(1+e*d)-1)*(1-sp.sqrt(1-e*(1-d)))
P = sp.simplify(sp.integrate(sp.expand(f), (d, 0, 1)))
print("P(e) =", P)
Pl = sp.simplify(P.subs(e, 8/lam))
print("P(lam) =", Pl)
print("series:", sp.series(P, e, 0, 9))
# tail integral 8^(2/3) int_0^1 e^(-5/3) P de
I8 = sp.integrate(e**sp.Rational(-5,3)*P, (e, 0, 1))
print("I8 sym:", I8)
try:
    print("I8 simplified:", sp.simplify(I8), sp.N(I8, 30))
except Exception as ex:
    print("fail", ex)
