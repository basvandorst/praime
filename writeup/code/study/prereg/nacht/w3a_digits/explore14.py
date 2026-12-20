from lib import *
from math import sqrt
for n in (18, 20, 21, 22, 23, 24):
    L = irr(n); N = len(L)
    d = []
    for i in range(1, n):
        c = sum((f >> i) & 1 for f in L)
        d.append(c - N / 2)
    s = sqrt(N)
    print(n, "sum delta/sqrtN %.2f" % (sum(d) / s), " ".join("%+.1f" % (x / s) for x in d))
