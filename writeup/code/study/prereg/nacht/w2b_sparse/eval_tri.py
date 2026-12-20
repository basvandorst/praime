import json, math
from model import *
from pyddf import factor_count, from_exps
train = load('tri_train.txt')
test = load('test_tri.txt')
allrows = dict(train); allrows.update(test)
irr_train = lambda m, kk: (m == 1) or ((m, kk) in train and train[(m, kk)][0] == 1)
N1, N2 = 301, 700
out = {}
t1v = []; t1n = 0
for (n, k), (r, pat) in test.items():
    if n % 2 == 0 and k % 2 == 0: continue
    t1n += 1
    if r < 0 or (r % 2 == 1) != swan_odd(n, k): t1v.append((n, k))
t1c = [(n, k) for n, k in t1v if (lambda rr: rr < 0 or (rr % 2 == 1) != swan_odd(n, k))(factor_count(from_exps([n, k, 0])))]
out['T1'] = {'checked': t1n, 'violations': len(t1v), 'confirmed': len(t1c), 'examples': t1c[:5]}
t2v = []; t2n = 0
for (n, k), (r, pat) in test.items():
    if r != 1: continue
    d = math.gcd(n, k)
    if d == 1: continue
    t2n += 1
    m = n // d
    ok = d % 2 == 1 and (m == 1 or allrows[(m, k // d)][0] == 1) and all(m % ordp(p) == 0 for p in prime_factors(d))
    if not ok: t2v.append((n, k))
out['T2'] = {'irreducible_gcd_gt1': t2n, 'violations': len(t2v), 'examples': t2v[:5]}
pr = json.load(open('pred_tri_test.json'))
c1, c1se, d1 = 1.0434, 0.0548, 1.42
c2, c2se = 1.0646, 0.0573
T1 = {}; T2 = {}
for n in range(N1, N2 + 1):
    T1[n] = sum(1 for k in range(1, n) if test[(n, k)][0] == 1 and math.gcd(n, k) == 1)
    T2[n] = sum(1 for k in range(1, n) if test[(n, k)][0] == 1 and math.gcd(n, k) > 1)
S1 = sum(T1.values()); S2 = sum(T2.values())
out['T3'] = {'S1': S1, 'pred': 991.3, 'interval': [773, 1210], 'pass': 773 <= S1 <= 1210, 'ratio_to_uncal_E': S1 / sum(v['E1'] for v in pr.values())}
out['T4'] = {'S2': S2, 'pred': 247.0, 'interval': [196, 298], 'pass': 196 <= S2 <= 298, 'ratio_to_uncal_E': S2 / sum(v['E2'] for v in pr.values())}
iv = {1: (229, 437), 2: (37, 129), 3: (0, 8), 4: (98, 234), 5: (0, 7), 6: (36, 128), 7: (222, 426), 0: (0, 0)}
cl = {}
for n in range(N1, N2 + 1):
    cl.setdefault(n % 8, [0, 0.0]); cl[n % 8][0] += T1[n]; cl[n % 8][1] += c1 * pr[str(n)]['E1']
out['T5'] = {r: {'obs': cl[r][0], 'pred': round(cl[r][1], 1), 'interval': iv[r], 'pass': iv[r][0] <= cl[r][0] <= iv[r][1]} for r in sorted(cl)}
out['T5']['all_pass'] = all(v['pass'] for v in out['T5'].values())
Z = sum(1 for n in range(N1, N2 + 1) if n % 8 and T1[n] + T2[n] == 0)
out['T6'] = {'Z': Z, 'pred': 139.7, 'interval': [124, 156], 'pass': 124 <= Z <= 156}
out['T7'] = {'obs_class2': cl[2][0], 'threshold': 95, 'pass': cl[2][0] >= 95}
num = den = 0.0
for n in range(N1, N2 + 1):
    v = pr[str(n)]
    num += (T1[n] - c1 * v['E1']) ** 2
    den += sum(4 * c1 * p * (1 - c1 * p) for p, cc, m in v['pairs'] if cc)
D = num / den
out['T8'] = {'D': D, 'interval': [1.10, 1.80], 'pass': 1.10 <= D <= 1.80}
P = {}
for (n, k) in test:
    if 2 * k > n + 8: continue
    p = EC(n, k, irr_train)
    if p: P[(n, k)] = p * (c1 if math.gcd(n, k) == 1 else 1.0)
B = 0; I = 0.0
for dn, dk in ((0, 1), (0, 2), (0, 4), (2, 0), (6, 0), (8, 0)):
    for (n, k), p in P.items():
        if 2 * k > n: continue
        q = P.get((n + dn, k + dk))
        if not q or k + dk >= n + dn or n + dn > N2: continue
        B += test[(n, k)][0] == 1 and test[(n + dn, k + dk)][0] == 1
        I += p * q
out['T9'] = {'B': B, 'I': I, 'z': (B - I) / math.sqrt(I), 'pass': abs(B - I) <= 3 * math.sqrt(I)}
Ttot = {n: T1[n] + T2[n] for n in range(N1, N2 + 1)}
out['T_per_n_sample'] = {n: Ttot[n] for n in range(N1, N1 + 24)}
json.dump(out, open('eval_tri.json', 'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
