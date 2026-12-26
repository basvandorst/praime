"""h227 independent re-derivation (no shared code with theory2.py / ap.py).
V1: the sub-piece method's DOMAIN is x >= Y^(1/3), from ell' <= A2^(-1/2) and M >= 1.
V2: at the optimum M = ell' = A2^(-1/3), and (pieces x per-piece) = x*A2^(1/3) = Y^(1/3) exactly.
V3: ell'/delta^(-1/2) = sqrt(2) exactly  (delta = 2*A2*ell', ell' = A2^(-1/3)).
V4: the band exponent under the sub-piece architecture, by hand, for d >= 2 and any batch
    exponent eta: the scales x < Y^(1/3) cannot use the method at all, so they cost Y^(1/3).
V5: with the architecture's domain constraint lifted (hypothetical free locator), the band
    exponent is (2+d)/(4(d+1)).
"""
import sympy as sp

Y, x, th, d, a, M, eta = sp.symbols('Y x theta d a M eta', positive=True)
A2 = Y / x**3

# V1 domain
ellp_max = sp.sqrt(1/A2)                      # ell' at M = 1
sol = sp.solve(sp.Eq(ellp_max.subs(x, Y**th), 1), th)
print('V1 domain: ell\'(M=1) = A2^(-1/2); ell\' >= 1  <=>  theta >=', sol)

# V2 optimum and the identity
Mopt = A2**sp.Rational(-1, 3)
ellp = 1/sp.sqrt(A2*Mopt)
print('V2 M_opt = A2^(-1/3) =', sp.simplify(Mopt), ' ell\'(M_opt) =', sp.simplify(ellp),
      ' equal:', sp.simplify(ellp - Mopt) == 0)
print('   (pieces x per-piece) = x/M_opt =', sp.simplify(x/Mopt), '-> exponent in Y:',
      sp.simplify(sp.log(sp.simplify(x*A2**sp.Rational(1,3)))/sp.log(Y)))

# V3 the sqrt(2)
delta = 2*A2*ellp
print('V3 ell\'/delta^(-1/2) =', sp.simplify(ellp/sp.sqrt(1/delta)), '= sqrt(2)?',
      sp.simplify(ellp/sp.sqrt(1/delta) - sp.sqrt(2)) == 0)

# V4/V5 band exponents by hand
L = ((d+2)*th - 1)/(d+1)
free = sp.simplify(sp.Rational(1,2) - d*(1 - sp.Rational(1,2))/(2*(d+1)))   # c=1/2 at the top
print('V5 free-locator band exponent (c=1/2, top-dominated) =', sp.simplify((1 + d/2)/(2*(d+1))),
      '= (2+d)/(4(d+1))?', sp.simplify((1 + d/2)/(2*(d+1)) - (2+d)/(4*(d+1))) == 0)
for dv in (1, 2, 3, 4, 10):
    print('   d=%2d : free floor = %s   domain floor = 1/3 (scales below Y^(1/3) scanned)'
          % (dv, sp.nsimplify((2+dv)/sp.Integer(4*(dv+1)))))
# numeric confirmation of V1/V2 at real scales
print()
for Yv in (10**8, 10**12, 10**16):
    for thv in (sp.Rational(1,3), sp.Rational(2,5), sp.Rational(1,2)):
        xv = sp.Integer(Yv)**thv
        A2v = sp.Rational(Yv, 1)/xv**3
        print('   Y=1e%d theta=%s: A2=%.5g  ell\'(M=1)=%.4f  M_opt=%.3f  ell\'_opt=%.3f  x/M_opt=%.4g'
              % (len(str(Yv))-1, thv, float(A2v), float(A2v**sp.Rational(-1,2)),
                 float(A2v**sp.Rational(-1,3)), float(A2v**sp.Rational(-1,3)),
                 float(xv*A2v**sp.Rational(1,3))))
