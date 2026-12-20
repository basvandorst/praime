import json
from math import sqrt
from validate_counts import formula
P = json.load(open("poscount_train.json"))
def zprofile(n, cnt):
    N = formula(n)
    T = 2 ** (n - 2) - (2 ** (n // 2 - 2) if n % 2 == 0 else 0)
    out = []
    for i in range(1, n // 2 + 1):
        e = N * 2 ** (n - 3) / T if (n % 2 == 0 and i % 2 == 1) else N / 2
        out.append((i, (cnt[i] - e) / sqrt(N / 4)))
    return out
for c in (0, 1, 2):
    tz = tp = 0
    rows = []
    for n in range(12, 25):
        zs = zprofile(n, P[str(n)])
        sz = sum(z * z for i, z in zs); sp = sum(max(i - c, 0) / n for i, z in zs)
        rows.append("%d:%.2f" % (n, sz / sp)); tz += sz; tp += sp
    print("c=%d pooled ratio %.3f" % (c, tz / tp), " ".join(rows))
bins = {}
for n in range(12, 25):
    for i, z in zprofile(n, P[str(n)]):
        k = round(4 * i / n * 2) / 2
        bins.setdefault(k, []).append((z * z, (i - 1) / n))
for k in sorted(bins):
    v = bins[k]
    print("i/n*4 ~ %.1f: mean z^2 %.3f  pred (i-1)/n %.3f  (%d)" % (k, sum(a for a, b in v) / len(v), sum(b for a, b in v) / len(v), len(v)))
