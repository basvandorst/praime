import json, math
from tri_lib import load
rows = load('tri_train.txt')
pr = json.load(open('pred_tri_train.json'))
T1 = T2 = 0; E1 = E2 = 0.0; V2 = 0.0
cls = {}
for ns, v in pr.items():
    n = int(ns)
    t1 = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1 and math.gcd(n, k) == 1)
    t2 = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1 and math.gcd(n, k) > 1)
    T1 += t1; T2 += t2; E1 += v['E1']; E2 += v['E2']; V2 += v['V2']
c1 = T1 / E1; c2 = T2 / E2
num1 = den1 = num2 = 0.0; z = 0; pz = vz = 0.0
for ns, v in pr.items():
    n = int(ns)
    t1 = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1 and math.gcd(n, k) == 1)
    t2 = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1 and math.gcd(n, k) > 1)
    num1 += (t1 - c1 * v['E1']) ** 2; den1 += 2 * c1 * v['E1']
    num2 += (t2 - c2 * v['E2']) ** 2
    if n % 8:
        q = 1.0
        for p, cop, m in v['pairs']: q *= max(0.0, 1 - min(1.0, p * (c1 if cop else 1)))
        z += (t1 + t2) == 0; pz += q; vz += q * (1 - q)
print(json.dumps({'T1': T1, 'E1': E1, 'c1': c1, 'c1_se': math.sqrt(2 * T1) / E1, 'disp1': num1 / den1, 'T2': T2, 'E2': E2, 'c2': c2, 'c2_se': math.sqrt(V2) / E2, 'disp2': num2 / V2, 'zeros': z, 'zeros_pred': pz, 'zeros_sd': vz ** .5}, indent=1))
