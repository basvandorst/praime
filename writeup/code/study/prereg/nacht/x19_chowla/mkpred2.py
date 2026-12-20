import math, collections, json
kap = collections.defaultdict(dict)
for fn in ['data/fine.txt', 'data/train_2p22.txt']:
    for l in open(fn):
        a = l.split()
        if a[0] not in ('mu', 'lam', 'mu_odd', 'lam_odd'): continue
        kap[a[0]][int(a[2])] = float(a[a.index('kappa') + 1])
B1 = [8388608, 12000000, 16777216, 25000000, 33554432]
for x in B1:
    for l in open(f'data/blind_{x}.txt'):
        a = l.split()
        kap[a[0]][x] = float(a[a.index('kappa') + 1])
B2 = [67108864, 134217728, 268435456]
out = {'blind_x': B2, 'models': {}}
for f in ['mu', 'mu_odd', 'lam', 'lam_odd']:
    pts = []
    for o in [20, 21, 22]:
        xs = [x for x in kap[f] if 2**o <= x < 2**(o + 1)]
        xm = math.exp(sum(math.log(x) for x in xs) / len(xs))
        zm = sum((kap[f][x] - 1) * math.sqrt(x) for x in xs) / len(xs)
        pts.append((xm, zm))
    for x in B1:
        pts.append((x, (kap[f][x] - 1) * math.sqrt(x)))
    n = len(pts)
    m1 = sum(z for _, z in pts) / n
    s1 = math.sqrt(sum((z - m1) ** 2 for _, z in pts) / (n - 1))
    u = [1 / math.sqrt(x) for x, _ in pts]
    a3 = -sum(z * ui for (x, z), ui in zip(pts, u)) / sum(ui * ui for ui in u)
    s3 = math.sqrt(sum((z + a3 * ui) ** 2 for (x, z), ui in zip(pts, u)) / (n - 1))
    d = {'points': pts, 'M1': {'z': m1, 'sigma': max(s1, 2.5), 'rms': s1, 'pred': [m1] * 3},
         'M3': {'a': a3, 'sigma': max(s3, 2.5), 'rms': s3, 'pred': [-a3 / math.sqrt(x) for x in B2]},
         'M0': {'pred': [0.06 if f.startswith('mu') else 1.6] * 3, 'sigma': 3.06 if f.startswith('mu') else 4.35}}
    out['models'][f] = d
    print(f, 'M1 %.3f rms %.3f' % (m1, s1), 'M3 a %.0f rms %.3f pred' % (a3, s3), [round(v, 3) for v in d['M3']['pred']])
    for A in ['M1', 'M3', 'M0']:
        row = []
        for Bm in ['M1', 'M3', 'M0']:
            if A == Bm: continue
            c = sum(((d[A]['pred'][i] - d[Bm]['pred'][i]) / d[Bm]['sigma']) ** 2 for i in range(3))
            row.append('%s %.1f' % (Bm, c))
        print('   data at', A, '->', row)
json.dump(out, open('PRED2_x19.json', 'w'), indent=1)
