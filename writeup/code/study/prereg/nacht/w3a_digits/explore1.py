from lib import *
from collections import Counter
for n in range(12, 25):
    L = irr(n); N = len(L)
    C = Counter(wt(x) for x in L)
    P = base_w(n)
    s = (2 ** (n / 2)) / n
    row = []
    for w in sorted(P):
        row.append("%d:%+.2f" % (w, (C[w] - N * P[w]) / s))
    print(n, N, " ".join(row))
