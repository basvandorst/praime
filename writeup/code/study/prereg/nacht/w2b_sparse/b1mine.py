from collections import defaultdict, Counter
cls = defaultdict(lambda: [0, 0])
for fn, lo in (('pent_train.txt', 30), ('pent_samp_train.txt', 100)):
    for line in open(fn):
        n, a, b, c, r, c1, c2 = map(int, line.split())
        if r < 0 or n < lo or n % 2 == 0: continue
        mids = (a, b, c)
        bad = [e for e in mids if e % 4 not in (0, n % 4)]
        if len(bad) != 1: continue
        e = bad[0]
        good = sorted(x % 8 for x in mids if x != e)
        pos = sum(1 for x in mids if x > e)
        key = (n % 16, e % 16, tuple(good), pos)
        cls[key][r % 2] += 1
h = Counter()
for k, v in cls.items():
    if sum(v) < 40: continue
    f = v[1] / sum(v)
    h[round(f * 10)] += 1
print('histogram of odd fraction (x/10) over classes with >=40 rows:', sorted(h.items()))
const = [(k, v) for k, v in cls.items() if sum(v) >= 40 and min(v) == 0]
print('constant classes', len(const), 'of', sum(1 for v in cls.values() if sum(v) >= 40))
for k, v in sorted(const)[:30]: print(k, v)
