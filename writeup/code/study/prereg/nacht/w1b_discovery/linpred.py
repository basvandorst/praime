from lib import loadD
import math, sys
k = int(sys.argv[1]); mode = sys.argv[2]; LO = int(sys.argv[3]); HI = int(sys.argv[4])
def counts(n):
    D = loadD(n); c = {}
    mask = (1 << k) - 1
    for u, b in enumerate(D):
        if b:
            P = (1 << n) ^ 3 ^ (u << 1) ^ (u << 2)
            key = P & mask if mode == 'low' else (P >> (n - k)) & mask
            c[key] = c.get(key, 0) + 1
    return c
def norm(c):
    keys = sorted(c); mu = sum(c.values()) / len(keys)
    return {a: (c[a] - mu) / math.sqrt(mu) for a in keys}
C = {n: norm(counts(n)) for n in range(LO, HI + 1)}
def corr(x, y):
    keys = [a for a in x if a in y]
    X = [x[a] for a in keys]; Y = [y[a] for a in keys]; N = len(keys)
    mx = sum(X) / N; my = sum(Y) / N
    sxy = sum((a - mx) * (b - my) for a, b in zip(X, Y)); sxx = sum((a - mx) ** 2 for a in X); syy = sum((b - my) ** 2 for b in Y)
    return sxy / math.sqrt(sxx * syy)
dbar = k - 3 + 2.0 ** (2 - k)
ncls = len(C[HI])
for lag in (1, 2, 3):
    vals = [corr(C[n], C[n + lag]) for n in range(LO, HI + 1 - lag)]
    pred = -1 / (dbar * 2 ** (lag / 2))
    m = sum(vals) / len(vals)
    print('k %d %s lag %d pairs %d mean %.4f pred %.4f  noise(mean) %.4f  vals %s' % (k, mode, lag, len(vals), m, pred, 1 / math.sqrt(ncls * len(vals)), ' '.join('%.3f' % v for v in vals)), flush=True)
