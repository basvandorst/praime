# Referee h139 item 3: the area of B_t = {(u,y): u^2 gamma + |y| <= t} (numerical vs (8/3) t^(3/2) gamma^(-1/2) vs the brief's 4/3),
# the Minkowski constant, and the sharp constant C(p,q) = min_{1<=k<q} dist_q(kp)/(1 - k^2/q^2) over q <= Q (sup claimed 4/3 at (1,2)).
import numpy as np, json, sys
from math import gcd
t, g = 0.37, 0.013
L = np.sqrt(t / g); u = np.linspace(-L, L, 2000001); area_num = np.trapezoid(2 * (t - g * u * u), u)
area_formula = (8 / 3) * t ** 1.5 / np.sqrt(g); area_brief = (4 / 3) * t ** 1.5 / np.sqrt(g)
Q = int(sys.argv[1]); best = (0, None)
rows = []
for q in range(2, Q + 1):
    kk = np.arange(1, q); den = 1 - (kk / q) ** 2
    for p in range(1, q):
        if gcd(p, q) != 1: continue
        d = (kk * p) % q; d = np.minimum(d, q - d)
        C = float((d / den).min())
        if C > best[0]: best = (C, (p, q))
    if q in (2, 3, 5, 10, 50, 100, Q): rows.append(dict(q=q, best_so_far=best[0], at=best[1]))
# along p = 2: C(2,q) -> 4/3 ?
c2 = {}
for q in (11, 51, 201, 599, 1201):
    kk = np.arange(1, q); den = 1 - (kk / q) ** 2; d = (kk * 2) % q; d = np.minimum(d, q - d); c2[q] = float((d / den).min())
res = dict(area_numeric=float(area_num), area_formula_8_3=float(area_formula), area_brief_4_3=float(area_brief),
           minkowski_t_const=(1.5) ** (2 / 3), kcube_const=1.5, sup_C_to_Q=best[0], at=best[1], rows=rows, C_2_q=c2,
           note="C(p,q) = sup of q^3 gamma for which q is deciding at beta=p/q; Minkowski bound 3/2 > 4/3")
print(json.dumps(res)); json.dump(res, open(f'ref_minkowski_Q{Q}.json', 'w'))
