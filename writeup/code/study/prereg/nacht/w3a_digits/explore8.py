from hist import *
from math import sqrt
H = load("hist_train.txt")
for n in range(12, 25):
    S, I = H[n]["S"], H[n]["I"]
    ws = defaultdict(int); wi = defaultdict(int)
    for (w, b), v in S.items(): ws[w] += v
    for (w, b), v in I.items(): wi[w] += v
    tS, N = sum(ws.values()), sum(wi.values())
    row = []
    for w in range(3, n + 2, 2):
        e = N * ws[w] / tS
        row.append("%+5.1f" % ((wi[w] - e) / sqrt(e * (1 - N / tS))) if e > 0 else "  .  ")
    print("%2d" % n, " ".join(row))
