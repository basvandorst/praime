import json, math, sys
from model import *
from rule import rule_parity
from rule2 import rule2_parity
out = {}
for name, fin, fout, rule in (('P1R', 'test_pl1_in.txt', 'test_pl1_out.txt', rule_parity), ('P2R', 'test_pl2_in.txt', 'test_pl2_out.txt', rule2_parity)):
    cov = viol = nsq = 0; ns = []
    for li, lo in zip(open(fin), open(fout)):
        ex = list(map(int, li.split())); r = int(lo)
        p = rule(ex[0], ex[1:-1])
        if p is None: continue
        if r < 0: nsq += 1; continue
        cov += 1; ns.append(ex[0])
        if r % 2 != p: viol += 1
    out[name] = {'covered': cov, 'violations': viol, 'nonsqfree': nsq, 'n_range': [min(ns), max(ns)] if ns else None}
if len(sys.argv) > 1:
    rows = load('tri_train.txt'); rows.update(load('test_tri.txt'))
    t2 = load('test_tri2.txt')
    all_rows = dict(rows); all_rows.update(t2)
    v1 = 0; n1 = 0; v2 = 0; n2 = 0
    for (n, k), (r, pat) in t2.items():
        if not (n % 2 == 0 and k % 2 == 0):
            n1 += 1
            if r < 0 or (r % 2 == 1) != swan_odd(n, k): v1 += 1
        if r == 1 and math.gcd(n, k) > 1:
            n2 += 1; d = math.gcd(n, k); m = n // d
            ok = d % 2 == 1 and (m == 1 or all_rows[(m, k // d)][0] == 1) and all(m % ordp(p) == 0 for p in prime_factors(d))
            v2 += not ok
    out['T1R'] = {'checked': n1, 'violations': v1}
    out['T2R'] = {'checked': n2, 'violations': v2}
    S1 = sum(1 for (n, k), (r, p) in t2.items() if r == 1 and math.gcd(n, k) == 1)
    S2 = sum(1 for (n, k), (r, p) in t2.items() if r == 1 and math.gcd(n, k) > 1)
    Z = sum(1 for n in range(701, 1001) if n % 8 and not any(t2[(n, k)][0] == 1 for k in range(1, n)))
    pr = json.load(open('pred_tri_test2.json'))
    out['T3R'] = {'S1': S1, 'pred': 716.1, 'interval': [582, 850], 'pass': 582 <= S1 <= 850, 'raw_model_E1': sum(v['E1'] for v in pr.values())}
    out['T4R'] = {'S2': S2, 'pred': 211.0, 'interval': [167, 255], 'pass': 167 <= S2 <= 255}
    out['T6R'] = {'Z': Z, 'pred': 106.9, 'interval': [93, 121], 'pass': 93 <= Z <= 121}
    k1 = [n for n in range(701, 1001) if t2[(n, 1)][0] == 1]
    out['k1_family_701_1000'] = k1
print(json.dumps(out, indent=1))
json.dump(out, open('eval_r4.json', 'w'), indent=1)
