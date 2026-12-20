from hist import *
import random
random.seed(5)
H = load("hist_train.txt")
def wh(h):
    c = defaultdict(int)
    for (w, b), v in h.items(): c[w] += v
    return c
def chi(n, ci, cs, lo=9, hiofs=7):
    tS, N = sum(cs.values()), sum(ci.values())
    corr = 1 - N / tS
    x = d = 0
    for k in cs:
        if k < lo or k > n + 1 - hiofs: continue
        e = N * cs[k] / tS
        if e < 20: continue
        x += (ci[k] - e) ** 2 / (e * corr); d += 1
    return x, d
for kind in ("I", "P2", "P3"):
    tx = td = 0; row = []
    for n in range(16, 25):
        x, d = chi(n, wh(H[n][kind]), wh(H[n]["S"]))
        row.append("%.2f" % (x / d)); tx += x; td += d
    print(kind, " ".join(row), "pooled %.3f dof %d" % (tx / td, td))
from math import comb
for trial in range(3):
    tx = td = 0
    for n in range(16, 25):
        cs = wh(H[n]["S"]); N = sum(wh(H[n]["I"]).values())
        ws = sorted(cs); tot = sum(cs.values())
        cum = []; acc = 0
        for w in ws: acc += cs[w]; cum.append(acc)
        import bisect
        ci = defaultdict(int)
        for _ in range(N // 2):
            r = random.randrange(tot); w = ws[bisect.bisect_right(cum, r)]
            ci[w] += 2
        x, d = chi(n, ci, cs); tx += x; td += d
    print("MC pair model pooled %.3f" % (tx / td))
