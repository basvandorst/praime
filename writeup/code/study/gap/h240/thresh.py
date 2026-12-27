import sympy as sp
Y,eps=sp.symbols('Y epsilon',positive=True)
K0=sp.Rational(11447,10000)*Y**sp.Rational(1,6)
X=sp.sqrt(Y)
triv=X/K0                      # trivial bound per harmonic
need=eps*Y**sp.Rational(1,3)/K0    # budget per harmonic (eps Y^(1/3) over K_0 harmonics)
print('trivial per harmonic :', sp.simplify(triv), '=', sp.nsimplify(sp.simplify(triv/Y**sp.Rational(1,3))))
inner=sp.sqrt(X)               # PERFECT square-root cancellation
allowed=sp.simplify(need/inner)
print('allowed ||hat G||_1  :', allowed)
print('exponent of Y        :', sp.degree(sp.Poly(sp.log(allowed/eps).rewrite(sp.log),sp.log(Y))) if False else sp.simplify(sp.log(allowed/eps)/sp.log(Y)))
for k in (12,24,48):
    print(f'  Y=1e{k}: allowed = {float(allowed.subs({Y:10**k,eps:1})):.4g}   achieved 0.277   deficit = {0.277/float(allowed.subs({Y:10**k,eps:1})):.4g}')
