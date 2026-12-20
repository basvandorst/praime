import sys, json
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x24_consec_theory/src')
from common import *
from lsq import lstsq
Cn = json.load(open(f"{W}/out/los_constants_fixed.json"))
res = {}
for q in (3, 4, 5, 7, 8):
    S = load_soe(q, f"{W}/out/soe_q{q}_large.txt")
    f_ = phi(q); c = Cn[str(q)]
    res[q] = {}
    Ls = sorted(S)
    for key in c['c1']:
        cell = tuple(int(x) for x in key.split(','))
        if cell[0] > cell[1] and (cell[1], cell[0]) in [tuple(map(int, k.split(','))) for k in c['c1']]: pass
        c1, c2 = c['c1'][key], c['c2'][key]
        d1 = 0.75 * c1
        ys, X = [], []
        for L in Ls:
            soe = norm({k: v[0] + v[1] + v[2] for k, v in S[L].items()}, q)[cell]
            LL = log(L)
            r = (soe - c1 * LL / L - c2 / L) * L * L - d1 * LL * LL
            ys.append(r); X.append([LL, 1.0, LL ** 3 / L, LL ** 2 / L])
        co, rr = lstsq(X, ys)
        co2, rr2 = lstsq(X[1:], ys[1:])
        co3, rr3 = lstsq([x[:3] for x in X], ys)
        res[q][key] = {"c1": c1, "c2": c2, "d1": d1, "d2": co[0], "d3": co[1], "d2_alt": [co2[0], co3[0]], "d3_alt": [co2[1], co3[1]]}
    print(f"q={q}")
    for key, v in sorted(res[q].items()):
        print(f"  ({key}) c1={v['c1']:+.4f} c2={v['c2']:+.4f} | d1={v['d1']:+.4f} d2={v['d2']:+.3f} [{v['d2_alt'][0]:+.3f},{v['d2_alt'][1]:+.3f}] d3={v['d3']:+.3f} [{v['d3_alt'][0]:+.3f},{v['d3_alt'][1]:+.3f}]")
json.dump(res, open(f"{W}/out/second_order_constants.json", "w"), indent=1)
