import json
from math import sqrt
from validate_counts import formula
P = json.load(open("poscount_train.json"))
for n in range(12, 25):
    cnt = P[str(n)]; N = formula(n)
    T = 2 ** (n - 2) - (2 ** (n // 2 - 2) if n % 2 == 0 else 0)
    fpc = 1 - N / T
    zs = []
    for i in range(1, n):
        if n % 2 == 0 and i % 2 == 1: e = N * 2 ** (n - 3) / T
        else: e = N / 2
        zs.append((cnt[i] - e) / sqrt(N / 4 * fpc))
    half = zs[: (n - 1 + 1) // 2]
    print(n, "rms z %.3f" % sqrt(sum(z * z for z in half) / len(half)), "max %.2f" % max(abs(z) for z in half))
