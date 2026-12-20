from sigpred import actual
from pf import factor, deg
from collections import Counter
vals = {n: actual(n) for n in range(4, 22)}
for line in open('test_sigma.txt'):
    n, I, s = map(int, line.split()); vals[n] = s
for n in sorted(vals):
    s = vals[n]
    if not s: print(n, 'zero'); continue
    c = Counter(factor(s))
    byk = Counter()
    for q, e in c.items(): byk[deg(q)] = e
    print(n, 'deg', deg(s), 'exps(k:e)', dict(sorted(byk.items())), 'lowbit', (s & -s).bit_length() - 1)
