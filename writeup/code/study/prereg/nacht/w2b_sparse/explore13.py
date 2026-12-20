import json, math
from model import *
from collections import defaultdict
rows = load('tri_train.txt')
irr = lambda m, kk: (m == 1) or ((m, kk) in rows and rows[(m, kk)][0] == 1)
obs = defaultdict(int); exp = defaultdict(float)
for (n, k), (r, pat) in rows.items():
    if n < 40 or math.gcd(n, k) != 1: continue
    p = 1.0434 * EC(n, k, irr)
    obs[k] += r == 1; exp[k] += p
out = []
for k in exp:
    if exp[k] > 0:
        e = exp[k]; o = obs[k]
        z = (o - e) / math.sqrt(e)
        out.append((z, k, o, round(e, 2)))
out.sort(reverse=True)
print('top', out[:20])
print('bottom', out[-8:])
chi = sum(z * z for z, k, o, e in out) / len(out)
print('mean z^2 over k', round(chi, 3), 'num k', len(out))
