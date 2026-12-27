# Idea 42, items 2 and 3: exponent algebra in exact rationals, plus the levelling measurement.
import json
from fractions import Fraction as F
import sympy as sp

res = {}
th, ph, mu, Y = sp.symbols('theta phi mu Y', positive=True)

# --- item 2: levelling. sum_{m<=sqrt Y} (Y/m^2)^theta.
# exponent of the sum = max(theta, 1/2) with log at equality; for theta<1/2 it is EXACTLY 1/2.
# derive: Y^theta * sum m^(-2theta), sum_{m<=M} m^(-2theta) ~ M^(1-2theta)/(1-2theta), M=Y^(1/2)
lev = sp.simplify(th + sp.Rational(1,2)*(1-2*th))
res['levelling_exponent_theta_lt_half'] = str(lev)          # must be 1/2 identically
res['levelling_constant'] = '1/(1-2*theta)'

# --- item 3, split with a general dual-side exponent phi:
# cost = Y^theta * M^(1-2theta)  +  (Y/M^2)^phi ,  M = Y^u
tot = sp.solve(sp.Eq(th + u*(1-2*th), ph*(1-2*u)) if False else None) if False else None
u = sp.symbols('u', positive=True)
bal = sp.solve(sp.Eq(th + u*(1-2*th), ph*(1-2*u)), u)[0]
bal = sp.simplify(bal)
total = sp.simplify(ph*(1-2*bal))
res['balance_u'] = str(sp.factor(bal))
res['total_exponent_general'] = str(sp.simplify(sp.factor(total)))
res['total_at_phi_eq_theta'] = str(sp.simplify(total.subs(ph, th)))      # expect theta
res['total_at_phi_1'] = str(sp.simplify(total.subs(ph, 1)))              # expect 1/(3-2theta)
res['balance_u_at_phi_1'] = str(sp.simplify(bal.subs(ph, 1)))            # expect (1-theta)/(3-2theta)

# exact rational table
tab = {}
for t in [F(0), F(1,4), F(1,3), F(2,5), F(1,2), F(2,3)]:
    tt = sp.Rational(t.numerator, t.denominator)
    tab[str(t)] = {
        'split_sieved_dual_1/(3-2theta)': str(sp.nsimplify(total.subs({ph:1, th:tt}))),
        'split_symmetric': str(sp.nsimplify(total.subs({ph:tt, th:tt}))),
        'full_m_range_levelled': str(max(F(1,2), t)),
        'm=1 term alone': str(t),
        'overhead_exponent_sieved_minus_theta': str(sp.nsimplify(total.subs({ph:1, th:tt}) - tt)),
    }
res['table'] = tab

# P6: 1/(3-2theta) > theta  <=>  (2theta-1)(theta-1) < 0  <=>  1/2 < theta < 1
ineq = sp.simplify(sp.expand((1 - th*(3-2*th))))   # 1/(3-2t) - t > 0  <=> 1 - t(3-2t) > 0
res['P6_polynomial'] = str(sp.factor(ineq))        # expect (2theta-1)(theta-1)
res['P6_roots'] = [str(r) for r in sp.solve(ineq, th)]

# --- measured levelling: exponent of sum_{m<=sqrt Y}(Y/m^2)^theta between two scales
import mpmath as mp
mp.mp.dps = 30
meas = {}
for t in ['0', '1/4', '1/3', '9/20', '1/2', '2/3']:
    tv = mp.mpf(F(t).numerator)/mp.mpf(F(t).denominator)
    vals = []
    for Yv in [mp.mpf(10)**12, mp.mpf(10)**16]:
        M = int(mp.floor(mp.sqrt(Yv)))
        sexp = 2*tv
        if abs(sexp - 1) < mp.mpf('1e-20'):
            s = mp.log(M) + mp.euler
        else:
            s = mp.zeta(sexp) - mp.zeta(sexp, M+1)   # exact partial sum, all s != 1
        vals.append(mp.log(Yv**tv * s)/mp.log(Yv))
    meas[t] = [float(v) for v in vals]
res['measured_exponent_of_m_sum_at_1e12_and_1e16'] = meas
print(json.dumps(res, indent=1))
json.dump(res, open('cost.json','w'), indent=1)
