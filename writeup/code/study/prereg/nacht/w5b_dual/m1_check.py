from fractions import Fraction
import math
worst = 0
for L in range(29, 61):
    k = L - 1
    cnt = {}
    cnt[(1 % 3, 1)] = 1
    for i in range(1, k + 1):
        w = pow(2, i, 3)
        new = {}
        for (r, p), c in cnt.items():
            if i < k:
                new[(r, p)] = new.get((r, p), 0) + c
            key = ((r + w) % 3, p ^ 1)
            new[key] = new.get(key, 0) + c
        cnt = new
    tot = sum(cnt.values())
    both = sum(c for (r, p), c in cnt.items() if r and p)
    zr = sum(c for (r, p), c in cnt.items() if r)
    fr = sum(c for (r, p), c in cnt.items() if p)
    rr = Fraction(both * tot, zr * fr)
    pred = 1 + (math.sqrt(3) / 2) ** (L - 2) if L % 2 == 0 else 1.0
    err = abs(float(rr) - pred)
    worst = max(worst, err * 2 ** (L - 4))
    print(L, '%.12f %.12f err %.2e  err*2^(L-4) %.3f' % (float(rr), pred, err, err * 2 ** (L - 4)))
print('max err*2^(L-4) =', worst)
