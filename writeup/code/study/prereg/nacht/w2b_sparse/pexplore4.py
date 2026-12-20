from collections import defaultdict
odd = defaultdict(lambda: [0, 0, 0])
with open('pent_train.txt') as fh:
    for line in fh:
        n, a, b, c, r, c1, c2 = map(int, line.split())
        v = odd[n]; v[2] += 1
        if r < 0: continue
        v[0] += r % 2; v[1] += 1
for n in sorted(odd):
    if n >= 40:
        v = odd[n]
        print(n, n % 8, 'odd', v[0], 'sqfree', v[1], 'all', v[2], 'oddfrac %.4f' % (v[0] / v[1]), 'odd/all %.4f' % (v[0] / v[2]))
