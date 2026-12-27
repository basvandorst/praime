# The distinct-value variant: cost sum over distinct arguments v of v^theta. Predicted exponent (1+theta)/3.
import json
from math import isqrt, log
from fractions import Fraction as F
res = {}
import sympy as sp
th = sp.Symbol('theta', positive=True)
# derivation: distinct part m <= (2Y)^(1/3) contributes Y^th * sum m^(-2th) ~ Y^th (2Y)^((1-2th)/3)
# collapsed part contributes sum_{v <= Y^(1/3) 2^(-2/3)} v^th ~ Y^((1+th)/3)/(1+th)
e1 = sp.simplify(th + sp.Rational(1,3)*(1-2*th))
res['derived_exponent_both_parts'] = [str(e1), str(sp.Rational(1,3)*(1+th))]
res['closed_form_constant_distinct_count'] = ['2**(1/3) + 2**(-2/3)', str(sp.nsimplify(2**sp.Rational(1,3)+2**sp.Rational(-2,3))), float(2**(1/3)+2**(-2/3))]
tab = {}
for t in [F(0), F(1,4), F(1,3), F(2,5), F(1,2)]:
    tt = sp.Rational(t.numerator, t.denominator)
    tab[str(t)] = str(sp.nsimplify(sp.Rational(1,3)*(1+tt)))
res['distinct_variant_exponent_table'] = tab
# numeric confirmation at theta = 1/3
meas = {}
for Y in [10**8, 10**10, 10**12, 10**14]:
    M = isqrt(Y//2); seen = set(); s = 0.0
    for m in range(1, M+1):
        v = Y//(m*m)
        if v not in seen:
            seen.add(v); s += v**(1/3)
    meas[str(Y)] = [len(seen), s, log(s)/log(Y)]
res['measured_cost_theta_1_3'] = meas
print(json.dumps(res, indent=1))
json.dump(res, open('distcost.json','w'), indent=1)
