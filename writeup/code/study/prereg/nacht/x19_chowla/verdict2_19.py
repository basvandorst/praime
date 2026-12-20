import json, math
d = json.load(open('PRED2_x19.json'))
B = d['blind_x']
z = {}; kap = {}
for x in B:
    for fam in ['mu', 'lam']:
        for l in open(f'data/b2_{fam}_{x}.txt'):
            a = l.split()
            k = float(a[a.index('kappa') + 1])
            kap[(a[0], x)] = k; z[(a[0], x)] = (k - 1) * math.sqrt(x)
F = ['mu', 'mu_odd', 'lam', 'lam_odd']
for f in F:
    print(f, 'z', ' '.join('%.3f' % z[(f, x)] for x in B), '| kappa', ' '.join('%.9f' % kap[(f, x)] for x in B))
print('R1 L1:', 'PASS' if all(abs(kap[(f, x)] - 1) <= 25 / math.sqrt(x) for f in F for x in B) else 'FAIL')
chi = {}
for f in F:
    m = d['models'][f]; chi[f] = {}; ok = {}
    for k in ['M1', 'M3', 'M0']:
        r = [(z[(f, x)] - m[k]['pred'][i]) / m[k]['sigma'] for i, x in enumerate(B)]
        chi[f][k] = sum(v * v for v in r); ok[k] = all(abs(v) <= 3 for v in r)
    print('R3', f, {k: round(v, 2) for k, v in chi[f].items()}, 'pass', ok)
for fam, fs, thr in [('Moebius', ['mu', 'mu_odd'], -6.06), ('Liouville', ['lam', 'lam_odd'], -7.10)]:
    print('R2 sign', fam, 'PASS' if all(z[(f, x)] < 0 for f in fs for x in B) else 'FAIL')
    delta = sum(chi[f]['M3'] - chi[f]['M1'] for f in fs)
    print('R4', fam, 'Delta %.2f' % delta, 'z persists (M1)' if delta > 6 else ('z decays (M3)' if delta < -6 else 'UNDECIDED'))
    mean = sum(z[(f, x)] for f in fs for x in B) / 6
    print('R5 M0', fam, 'mean z %.3f' % mean, 'FAIL' if mean < thr else 'PASS')
