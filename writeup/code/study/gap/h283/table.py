"""P7: which cut produces Proposition 3's C=1/2 row. Exact rationals / symbolic only."""
import json
from sympy import symbols, Rational, simplify, together, factor, nsimplify
d, C = symbols('d C', positive=True)

# error-1/M cut: l = (x0^(d+2)/(M Y))^(1/(d+1)), M = l^C  =>  l = (x0^(d+2)/Y)^(1/(d+1+C))
# per-piece cost l^C (C >= 1/2 dominates l^(1-C)); pieces X/l; total = X * l^(C-1);
# top-dominated X = Y^(1/2) so l = Y^(d/(2(d+1+C))).
expo_M = Rational(1,2) + d*(C-1)/(2*(d+1+C))
# Proposition 3's closed form
T = (2 - C + C*d)/(2*(d + 2 - C))
# error-1 cut: l = (x0^(d+2)/Y)^(1/(d+1)), Theta(l) mismatches so per-piece cost l;
# total = (X/l)*l = X = Y^(1/2) for every d.
res = {}
res['expo_M at C=1/2 minus (d+3)/(2(2d+3))'] = str(simplify(expo_M.subs(C, Rational(1,2)) - (d+3)/(2*(2*d+3))))
res['expo_M minus Prop3 T(d,C)'] = str(simplify(expo_M - T))
res['Prop3 T at C=1 (the decisive row)'] = str(simplify(T.subs(C,1)))
res['error-1 cut total exponent'] = "1/2 for every d (X/l pieces x l cost = X = Y^(1/2))"
row = [str(simplify(expo_M.subs({C: Rational(1,2), d: k}))) for k in range(1,9)]
res['C=1/2 row from the 1/M cut'] = row
res['Prop3 table row'] = ['2/5','5/14','1/3','7/22','4/13','3/10','5/17','11/38']
res['rows identical'] = (row == res['Prop3 table row'])
for k,v in res.items(): print("%-42s %s" % (k, v))
json.dump(res, open("table.json","w"), indent=1)
