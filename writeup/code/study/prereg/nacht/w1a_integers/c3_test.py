import json
import math
from gam import gamma_cdf_mean1, norm_cdf
from c3_model import mean_shape

rows = json.load(open('out/k600.json'))
levels = (0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
ug, un = [], []
for d in range(3, 61):
    for r in rows:
        m, a = mean_shape(d, r['x'])
        y = r['E_pi'][str(d)] / m
        ug.append(gamma_cdf_mean1(a, y))
        un.append(norm_cdf((y - 1) * math.sqrt(a)))
dev = {}
ok = True
for name, u in (('gamma', ug), ('normal', un)):
    fr = [sum(1 for x in u if x < p) / len(u) for p in levels]
    dev[name] = sum(abs(f - p) for f, p in zip(fr, levels))
    print(name, ' '.join(f'{f:.3f}' for f in fr), f'sum|dev| {dev[name]:.3f}')
    if name == 'gamma':
        ok = all(abs(f - p) <= 2 * math.sqrt(p * (1 - p) / 480) + 0.01 for f, p in zip(fr, levels))
print('C3a', 'PASS' if ok else 'FAIL', '; C3b', 'PASS' if dev['gamma'] < dev['normal'] else 'FAIL')
