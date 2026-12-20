import math, collections, json
z = collections.defaultdict(dict)
kap = collections.defaultdict(dict)
for fn in ['data/fine.txt', 'data/train_2p22.txt']:
    for l in open(fn):
        a = l.split()
        if a[0] not in ('mu', 'lam', 'mu_odd', 'lam_odd'): continue
        x = int(a[2]); k = float(a[a.index('kappa') + 1])
        kap[a[0]][x] = k
for p in range(10, 23):
    for l in open(f'data/k{1<<p}.txt'):
        a = l.split()
        if a[0] == 'kappa_mu': kap['mu'][1 << p] = float(a[1])
        if a[0] == 'kappa_lam': kap['lam'][1 << p] = float(a[1])
B = [8388608, 12000000, 16777216, 25000000, 33554432]
out = {'blind_x': B, 'window': [2**20, 2**23], 'models': {}}
for f in ['mu', 'mu_odd', 'lam', 'lam_odd']:
    xs = sorted(x for x in kap[f] if 2**20 <= x < 2**23)
    zs = [(kap[f][x] - 1) * math.sqrt(x) for x in xs]
    n = len(xs)
    m1 = sum(zs) / n; s1 = math.sqrt(sum((v - m1) ** 2 for v in zs) / (n - 1))
    c2 = sum(-(kap[f][x] - 1) * math.log(x) for x in xs) / n
    r2 = [(kap[f][x] - 1) * math.sqrt(x) + c2 * math.sqrt(x) / math.log(x) for x in xs]
    s2 = math.sqrt(sum(v * v for v in r2) / (n - 1))
    a3 = sum(-(kap[f][x] - 1) * x for x in xs) / n
    r3 = [(kap[f][x] - 1) * math.sqrt(x) + a3 / math.sqrt(x) for x in xs]
    s3 = math.sqrt(sum(v * v for v in r3) / (n - 1))
    allx = sorted(x for x in kap[f] if x >= 2**16)
    zall = [(kap[f][x] - 1) * math.sqrt(x) for x in allx]
    d = {'n_train': n, 'train_z_min': min(zs), 'train_z_max': max(zs),
         'M1': {'z': m1, 'sigma': s1, 'pred': [m1] * 5},
         'M2': {'c': c2, 'sigma': s2, 'pred': [-c2 * math.sqrt(x) / math.log(x) for x in B]},
         'M3': {'a': a3, 'sigma': s3, 'pred': [-a3 / math.sqrt(x) for x in B]},
         'all_ge_2p16': {'n': len(zall), 'mean': sum(zall) / len(zall), 'min': min(zall), 'max': max(zall)}}
    out['models'][f] = d
    print(f, json.dumps(d, indent=None))
json.dump(out, open('PRED_x19.json', 'w'), indent=1)
