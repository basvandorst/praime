import math
from collections import defaultdict
cls = defaultdict(lambda: [0, 0])
tot = defaultdict(lambda: [0, 0, 0])
with open('pent_train.txt') as fh:
    for line in fh:
        n, a, b, c, r, c1, c2 = map(int, line.split())
        t = tot[n]; t[0] += 1
        if r < 0: continue
        t[1] += 1; t[2] += r == 1
        if n < 12: continue
        key = (n % 8, a % 8, b % 8, c % 8)
        cls[key][r % 2] += 1
print('n total sqfree irr irr*n/(4*sqfree)')
for n in sorted(tot):
    if n % 10 == 0 or n > 74: print(n, tot[n], round(tot[n][2] * n / 4 / tot[n][1], 3))
const = {k: v for k, v in cls.items() if (v[0] == 0) != (v[1] == 0)}
mixed = {k: v for k, v in cls.items() if v[0] and v[1]}
print('classes mod 8:', len(cls), 'constant parity:', len(const), 'mixed:', len(mixed))
print('constant-even (no irreducible possible):', sum(1 for v in const.values() if v[1] == 0), 'constant-odd:', sum(1 for v in const.values() if v[0] == 0))
print('rows in constant classes', sum(sum(v) for v in const.values()), 'in mixed', sum(sum(v) for v in mixed.values()))
mix_frac = sorted((v[1] / sum(v), k) for k, v in mixed.items())
print('mixed odd-fraction quantiles', [round(mix_frac[int(q * (len(mix_frac) - 1))][0], 3) for q in (0, .1, .25, .5, .75, .9, 1)])
