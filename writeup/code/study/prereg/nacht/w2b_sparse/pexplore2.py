from collections import defaultdict
cls = defaultdict(lambda: [0, 0])
rows = []
with open('pent_train.txt') as fh:
    for line in fh:
        n, a, b, c, r, c1, c2 = map(int, line.split())
        if r < 0 or n < 12: continue
        cls[(n % 8, a % 8, b % 8, c % 8)][r % 2] += 1
const = {k: v for k, v in cls.items() if (v[0] == 0) != (v[1] == 0)}
bypar = defaultdict(lambda: [0, 0, 0])
for k, v in cls.items():
    p = tuple(x % 2 for x in k)
    bypar[p][0] += 1
    if k in const: bypar[p][1] += 1
    bypar[p][2] += sum(v)
for p, v in sorted(bypar.items()): print('parity pattern n,a,b,c', p, 'classes', v[0], 'constant', v[1], 'rows', v[2])
print('sizes of constant classes min', min(sum(v) for v in const.values()))
for k in sorted(const)[:60]: print(k, const[k], end='; ')
