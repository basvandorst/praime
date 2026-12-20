from hist import *
from explore11 import chi, wh
R = load("rk_train.txt"); H = load("hist_train.txt")
for k in range(2, 9):
    tx = td = 0; row = []
    for n in range(16, 25):
        ref = R[n]["R%d" % k]
        ci = defaultdict(int)
        for (w, b), v in ref.items():
            if w & 1: ci[w] += v
        x, d = chi(n, ci, wh(H[n]["S"]))
        row.append("%.2f" % (x / d)); tx += x; td += d
    print("R%d" % k, " ".join(row), "pooled %.3f" % (tx / td))
