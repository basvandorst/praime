import json, sys
from model import *
rows = load('tri_train.txt'); rows.update(load('test_tri.txt'))
irr = lambda m, kk: (m == 1) or ((m, kk) in rows and rows[(m, kk)][0] == 1)
def per_n(n):
    E1 = E2 = V2 = 0.0; prs = []
    for k in range(1, n // 2 + 1):
        p = EC(n, k, irr)
        if p == 0: continue
        mult = 2 if 2 * k != n else 1
        cop = math.gcd(n, k) == 1
        prs.append((p, cop, mult))
        if cop: E1 += mult * p
        else:
            E2 += mult * p; V2 += mult * mult * p * (1 - min(p, 1))
    return E1, E2, V2, prs
lo, hi, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
res = {}
for n in range(lo, hi + 1):
    E1, E2, V2, prs = per_n(n)
    res[n] = {'E1': E1, 'E2': E2, 'V2': V2, 'pairs': [(round(p, 6), int(c), m) for p, c, m in prs]}
json.dump(res, open(out, 'w'))
