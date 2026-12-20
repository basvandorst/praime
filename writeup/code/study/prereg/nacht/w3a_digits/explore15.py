from lib import *
from math import sqrt
import json
res = {}
for n in range(6, 25):
    L = irr(n); N = len(L)
    cnt = [0] * (n + 1)
    for f in L:
        x = f; i = 0
        while x:
            if x & 1: cnt[i] += 1
            x >>= 1; i += 1
    res[n] = cnt
    d = [cnt[i] - N / 2 for i in range(1, n)]
    s = 2 ** (n / 2) / n
    do = sum(d[i - 1] for i in range(1, n) if i % 2); de = sum(d[i - 1] for i in range(1, n) if i % 2 == 0)
    print("%2d n%%8=%d odd %+8.1f (%+.3f s) even %+8.1f (%+.3f s)  " % (n, n % 8, do, do / s, de, de / s), " ".join("%+d" % round(x) for x in d))
json.dump(res, open("poscount_train.json", "w"))
