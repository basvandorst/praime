"""h230: the ladder's cost accounting, done from scratch. Symbolic."""
import sympy as sp, json

d, c, th, mu, lam, zeta = sp.symbols('d c theta mu lambda zeta', positive=True)

# piece at Taylor error < 1/M, M = ell^mu:  ell^(d+1) = x^(d+2)/(M Y), x = Y^theta, M = ell^mu
# => lam(d+1) = theta(d+2) - mu*lam - 1
lam_sol = sp.solve(sp.Eq(lam*(d+1), th*(d+2) - mu*lam - 1), lam)[0]
lam_min = sp.simplify(lam_sol.subs(mu, 1-c))          # minimal admissible mu = 1-c
E = sp.simplify(th - (1-c)*lam_min)                    # (pieces = theta-lam) x (cost = c*lam)
dE = sp.simplify(sp.diff(E, th))
total = sp.simplify(E.subs(th, sp.Rational(1,2)))      # top-dominated => theta = 1/2
req = sp.solve(sp.Eq(total, sp.Rational(1,3)), c)[0]   # c at which the rung ties Y^(1/3)

out = {'lambda(mu)': str(lam_sol), 'lambda(mu=1-c)': str(lam_min),
       'E(theta)': str(E), 'dE/dtheta': str(dE),
       'total': str(sp.factor(total)), 'c_star_star': str(sp.factor(req))}
print('lambda =', lam_min)
print('E(theta) =', E, '   dE/dtheta =', sp.simplify(dE))
print('total =', sp.factor(total))
print('c**(d) =', sp.factor(req))
# dE/dtheta > 0 for all c>0, d>0 ?
print('dE/dtheta positive for c in (0,1), d>=1:',
      sp.simplify(dE.subs({c: sp.Rational(1,2), d: 2})) > 0,
      [sp.nsimplify(dE.subs({c: sp.Rational(k,10), d: dd})) for k in (1,5,9) for dd in (1,2,4)])
tab = {}
for dd in range(1, 9):
    t_half = sp.nsimplify(total.subs({c: sp.Rational(1,2), d: dd}))
    tab[dd] = {'total_c_half': str(t_half), 'total_float': float(t_half),
               'c_star_star': str(sp.nsimplify(req.subs(d, dd))),
               'c_star_star_float': float(req.subs(d, dd)),
               'lambda_top': str(sp.nsimplify(lam_min.subs({c: sp.Rational(1,2), d: dd, th: sp.Rational(1,2)}))),
               'beats_third_with_c_half': bool(float(t_half) < 1/3 - 1e-12)}
    print(f"d={dd}: total(c=1/2)={tab[dd]['total_c_half']}={tab[dd]['total_float']:.6f}  "
          f"c**={tab[dd]['c_star_star']}={tab[dd]['c_star_star_float']:.4f}  ell=Y^{tab[dd]['lambda_top']}")
# limits
print('limits d->oo: total(c=1/2) =', sp.limit(total.subs(c, sp.Rational(1,2)), d, sp.oo),
      ' c** =', sp.limit(req, d, sp.oo))
# cross-check: 272's error<1 accounting reproduces (d+2)/(4(d+1)) at c=1/2
lam0 = (th*(d+2)-1)/(d+1)
E0 = sp.simplify(th - (1-c)*lam0)
print('error<1, c=1/2, total =', sp.factor(sp.simplify(E0.subs({th: sp.Rational(1,2), c: sp.Rational(1,2)}))))
print('272 old requirement (2d-1)/(3d) from total (1+cd)/(2(d+1)):',
      sp.factor(sp.solve(sp.Eq((1+c*d)/(2*(d+1)), sp.Rational(1,3)), c)[0]))
json.dump({'closed_form': out, 'table': tab}, open('theory.json','w'), indent=1)
