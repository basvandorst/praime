from lib import loadD
import math
CFG = [(8, 'low'), (10, 'low'), (14, 'low'), (16, 'low'), (8, 'top'), (10, 'top'), (14, 'top')]
Z = {}
for n in range(21, 27):
    D = loadD(n)
    cnt = {c: {} for c in CFG}
    for u, b in enumerate(D):
        if not b: continue
        P = (1 << n) ^ 3 ^ (u << 1) ^ (u << 2)
        for (k, mode) in CFG:
            key = P & ((1 << k) - 1) if mode == 'low' else (P >> (n - k)) & ((1 << k) - 1)
            d = cnt[(k, mode)]; d[key] = d.get(key, 0) + 1
    for c in CFG:
        d = cnt[c]; k, mode = c
        keys = [a for a in range(1 << k) if (mode == 'top' or a & 1)]
        mu = sum(d.values()) / len(keys)
        Z[(c, n)] = [(d.get(a, 0) - mu) / math.sqrt(mu) for a in keys]
    del D
    print('loaded', n, flush=True)
def corr(X, Y):
    N = len(X); mx = sum(X) / N; my = sum(Y) / N
    sxy = sum((a - mx) * (b - my) for a, b in zip(X, Y)); sxx = sum((a - mx) ** 2 for a in X); syy = sum((b - my) ** 2 for b in Y)
    return sxy / math.sqrt(sxx * syy)
PAIRS = {1: [(n, n + 1) for n in range(21, 26)], 2: [(n, n + 2) for n in range(21, 25)], 3: [(n, n + 3) for n in range(21, 24)]}
for c in CFG:
    k, mode = c
    keff = k if mode == 'low' else k + 1
    ncls = len(Z[(c, 21)])
    for m in (1, 2, 3):
        vals = [corr(Z[(c, a)], Z[(c, b)]) for a, b in PAIRS[m]]
        mean = sum(vals) / len(vals)
        pred = -2 ** (-m / 2) / (keff - 3 + 2.0 ** (2 - keff))
        tol = 3 / math.sqrt(ncls * len(vals)) + 0.01
        print('%s k=%d lag %d mean %.4f pred %.4f tol %.4f %s  vals %s' % (mode, k, m, mean, pred, tol, 'IN' if abs(mean - pred) <= tol else 'OUT', ' '.join('%.3f' % v for v in vals)), flush=True)
