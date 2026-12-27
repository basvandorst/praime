"""h247 / idea 22, step 1: is the (m,t) phase a binary quadratic form?

phi(m,t) = m*(alpha t^2 + beta t + gamma)  -- the phase of the m-th harmonic of
psi(P(t)) treated jointly in (m,t).  A theta sum needs a QUADRATIC FORM, i.e. a
constant Hessian.  Everything here is symbolic; no measurement.
"""
import sympy as sp

m, t, al, be, ga = sp.symbols('m t alpha beta gamma', real=True)

phi = m * (al * t**2 + be * t + ga)
print('phase phi(m,t) =', sp.expand(phi))
print('total degree    =', sp.Poly(phi, m, t).total_degree())
print('monomials       =', sp.Poly(phi, m, t).monoms())

H = sp.hessian(phi, (m, t))
det = sp.factor(sp.simplify(H.det()))
print('Hessian         =', H.tolist())
print('det Hessian     =', det)
print('det == -(2*alpha*t+beta)**2 ?', sp.simplify(det + (2*al*t + be)**2) == 0)
print('d(det)/dt       =', sp.simplify(sp.diff(det, t)), ' (non-zero => Hessian not constant)')
print('d(H[1,1])/dm    =', sp.simplify(sp.diff(H[1, 1], m)))

# A binary quadratic form in (m,t) would be a*m^2 + b*m*t + c*t^2.  Fit and compare.
a, b, c = sp.symbols('a b c')
Q = a*m**2 + b*m*t + c*t**2
diff = sp.expand(phi - Q)
sol = sp.solve([sp.Poly(diff, m, t).coeff_monomial(mon) for mon in
                [m**2, m*t, t**2]], [a, b, c], dict=True)
print('best quadratic-form fit coefficients:', sol)
print('residual after removing every quadratic monomial:',
      sp.expand(phi - (0*m**2 + be*m*t + 0*t**2)))

# The one-variable picture, for contrast: at fixed m the phase IS a quadratic in t.
print('at fixed m, degree in t =', sp.Poly(sp.expand(phi), t).total_degree(),
      ' leading coeff =', sp.expand(phi).coeff(t, 2))

# Stationary set of the Hessian determinant.
print('det vanishes iff t =', sp.solve(sp.Eq(2*al*t + be, 0), t))
