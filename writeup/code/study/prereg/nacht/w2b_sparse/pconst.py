import math, json
from collections import defaultdict
cls = defaultdict(lambda: [0, 0])
small_viol = defaultdict(list)
rows = []
def ordp(p):
    o, x = 1, 2 % p
    while x != 1: x = x * 2 % p; o += 1
    return o
def pf(m):
    out, p = [], 2
    while p * p <= m:
        if m % p == 0:
            out.append(p)
            while m % p == 0: m //= p
        p += 1
    if m > 1: out.append(m)
    return out
capelli_viol = 0; capelli_irr = 0
for fn in ('pent_train.txt', 'pent_samp_train.txt'):
    with open(fn) as fh:
        for line in fh:
            n, a, b, c, r, c1, c2 = map(int, line.split())
            if r < 0: continue
            g = math.gcd(math.gcd(n, a), math.gcd(b, c))
            if r == 1 and g > 1:
                capelli_irr += 1
                if g % 2 == 0 or any((n // g) % ordp(p) for p in pf(g)): capelli_viol += 1
            cls[(n % 8, a % 8, b % 8, c % 8)][r % 2] += 1
            rows.append((n, a, b, c, r % 2))
print('capelli: irreducible with g>1:', capelli_irr, 'violations', capelli_viol)
const = {k: (0 if v[1] == 0 else 1) for k, v in cls.items() if (v[0] == 0) != (v[1] == 0) and sum(v) >= 100}
print('constant classes (>=100 rows, all n>=4):', len(const), 'even', sum(1 for v in const.values() if v == 0), 'odd', sum(1 for v in const.values() if v == 1))
nearly = sorted(((min(v) / sum(v)), k, v) for k, v in cls.items() if k not in const)[:15]
print('nearest-to-constant mixed classes:', [(round(x, 4), k, v) for x, k, v in nearly])
json.dump({'%d,%d,%d,%d' % k: v for k, v in sorted(const.items())}, open('pent_const_classes.json', 'w'))
