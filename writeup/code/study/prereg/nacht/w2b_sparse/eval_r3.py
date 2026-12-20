import json, math
from collections import defaultdict
fit = json.load(open('bfit.json'))
fr = defaultdict(lambda: [0, 0])
for line in open('test_psb.txt'):
    n, a, b, c, r, c1, c2 = map(int, line.split())
    if r < 0 or n % 2 == 0: continue
    bad = sum(1 for e in (a, b, c) if e % 4 not in (0, n % 4))
    s = 1 if n % 8 in (1, 7) else -1
    fr[(s, bad)][r % 2] += 1
out = {}
for (s, bad), v in sorted(fr.items()):
    N = sum(v); bias = s * (v[1] / N - 0.5)
    if bad == 0:
        out['%d,0' % s] = {'N': N, 'bias': bias}
        continue
    f = fit['%d,%d' % (s, bad)]
    sig = math.sqrt(f['sd_pred360'] ** 2 + f['chi2dof'] * 0.25 / N)
    out['%d,%d' % (s, bad)] = {'N': N, 'bias': round(bias, 4), 'pred': round(f['pred360'], 4), 'sigma': round(sig, 4), 'z': round((bias - f['pred360']) / sig, 2), 'pass': abs(bias - f['pred360']) <= 3 * sig}
out['B1_pass'] = all(v.get('pass', True) for v in out.values() if isinstance(v, dict))
bb = lambda s, b: out['%d,%d' % (s, b)]['bias']
out['B1b_pass'] = all(bb(s, 1) > bb(s, 2) > bb(s, 3) and bb(s, 2) > 0.04 for s in (1, -1))
json.dump(out, open('eval_r3.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
