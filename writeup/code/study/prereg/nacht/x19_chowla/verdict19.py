import json, math
d = json.load(open('PRED_x19.json'))
B = d['blind_x']
z = {}; kap = {}
for x in B:
    for l in open(f'data/blind_{x}.txt'):
        a = l.split()
        k = float(a[a.index('kappa') + 1])
        kap[(a[0], x)] = k
        z[(a[0], x)] = (k - 1) * math.sqrt(x)
F = ['mu', 'mu_odd', 'lam', 'lam_odd']
print('blind z:')
for f in F:
    print(f, ' '.join('%.3f' % z[(f, x)] for x in B), '| kappa', ' '.join('%.9f' % kap[(f, x)] for x in B))
l1 = all(abs(kap[(f, x)] - 1) <= 25 / math.sqrt(x) for f in F for x in B)
print('L1 order-one law:', 'PASS' if l1 else 'FAIL')
for fam, fs in [('Moebius', ['mu', 'mu_odd']), ('Liouville', ['lam', 'lam_odd'])]:
    neg = all(z[(f, x)] < 0 for f in fs for x in B)
    print('L2 sign law', fam, 'PASS' if neg else 'FAIL')
    mean = sum(z[(f, x)] for f in fs for x in B) / 10
    thr = 0.06 - 2 * 3.06 if fam == 'Moebius' else 1.6 - 2 * 4.35
    print('M0 test', fam, 'mean z %.3f threshold %.3f' % (mean, thr), 'FAIL' if mean < thr else 'PASS')
res = {}
for f in F:
    m = d['models'][f]
    P = {k: m[k]['pred'] for k in ['M1', 'M2', 'M3']}
    S = {k: max(m[k]['sigma'], 2.5) for k in P}
    if f.startswith('mu'):
        P['M0'] = [0.06] * 5; S['M0'] = 3.06
    else:
        P['M0'] = [1.6] * 5; S['M0'] = 4.35
    chi = {}; ok = {}
    for k in P:
        r = [(z[(f, x)] - P[k][i]) / S[k] for i, x in enumerate(B)]
        chi[k] = sum(v * v for v in r); ok[k] = all(abs(v) <= 3 for v in r)
    order = sorted(chi, key=chi.get)
    dec = chi[order[1]] - chi[order[0]] > 9
    res[f] = (order[0], dec, chi, ok)
    print(f, 'chi2', {k: round(v, 2) for k, v in chi.items()}, 'pass', ok, 'winner', order[0], 'decisive' if dec else 'not decisive')
conf = all(res[f][3]['M1'] and res[f][2]['M2'] - res[f][2]['M1'] > 9 for f in ['mu', 'mu_odd'])
print('Headline M1 Moebius law:', 'CONFIRMED' if conf else 'NOT CONFIRMED')
