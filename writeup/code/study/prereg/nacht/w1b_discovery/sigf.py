from lib import *
from pf import *
from collections import Counter
for n in range(4, 22):
    D = loadD(n); s = 0
    for u, b in enumerate(D):
        if b: s ^= (1 << n) ^ 3 ^ (u << 1) ^ (u << 2)
    if s == 0: print(n, 0); continue
    c = Counter(factor(s))
    print(n, ' * '.join('(%s)^%d' % (ps(p), e) for p, e in sorted(c.items())))
