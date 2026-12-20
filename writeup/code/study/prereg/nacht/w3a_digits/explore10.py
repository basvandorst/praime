from hist import *
from math import sqrt
H = load("hist_train.txt")
def wh(h):
    c = defaultdict(int)
    for (w, b), v in h.items(): c[w] += v
    return c
def bh(h):
    c = defaultdict(int)
    for (w, b), v in h.items(): c[b] += v
    return c
for lab, fn, lo, hiofs in (("weight mid", wh, 9, 7), ("weight all", wh, 3, -1), ("b11 all", bh, 0, 0)):
    tx = td = 0
    row = []
    for n in range(12, 25):
        cs, ci = fn(H[n]["S"]), fn(H[n]["I"])
        tS, N = sum(cs.values()), sum(ci.values())
        corr = 1 - N / tS
        x = d = 0
        for k in cs:
            if k < lo or k > n + 1 - hiofs: continue
            e = N * cs[k] / tS
            if e < 20: continue
            x += (ci[k] - e) ** 2 / (e * corr); d += 1
        if d == 0: row.append("-"); continue
        row.append("%.2f" % (x / d)); tx += x; td += d
    print(lab, " ".join(row), "pooled %.3f dof %d" % (tx / td, td))
