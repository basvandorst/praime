from lib import *
from lib2 import rev
from collections import Counter
for n in range(4, 25, 2):
    L = irr(n)
    sr = [f for f in L if rev(f, n) == f]
    c4 = Counter(wt(f) % 4 for f in sr); c8 = Counter(wt(f) % 8 for f in sr)
    cb = Counter(b11(f) % 2 for f in sr)
    print(n, len(sr), dict(sorted(c4.items())), dict(sorted(c8.items())), "b11 parity", dict(sorted(cb.items())))
