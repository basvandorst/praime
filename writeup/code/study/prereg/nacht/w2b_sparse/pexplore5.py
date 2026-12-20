from collections import defaultdict, Counter
cls = defaultdict(lambda: [0, 0])
for fn, lo in (('pent_train.txt', 41), ('pent_samp_train.txt', 100)):
    with open(fn) as fh:
        for line in fh:
            n, a, b, c, r, c1, c2 = map(int, line.split())
            if r < 0 or n < lo: continue
            cls[(n % 8, a % 8, b % 8, c % 8)][r % 2] += 1
h = Counter()
for k, v in cls.items():
    f = v[1] / sum(v)
    h[round(f * 16)] += 1
print('class odd-fraction histogram (x/16):', sorted(h.items()))
par = defaultdict(lambda: [0, 0])
for k, v in cls.items():
    p = (k[0], tuple(x % 2 for x in k[1:]))
    par[p][0] += v[0]; par[p][1] += v[1]
for nn in range(8):
    print(nn, ' '.join('%s:%.3f' % (''.join(map(str, p[1])), v[1] / sum(v)) for p, v in sorted(par.items()) if p[0] == nn))
