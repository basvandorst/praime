from lib import loadD
import math, sys
k = int(sys.argv[1]); mode = sys.argv[2]
def counts(n):
    D = loadD(n); c = {}
    for u, b in enumerate(D):
        if b:
            P = (1 << n) ^ 3 ^ (u << 1) ^ (u << 2)
            key = P & ((1 << k) - 1) if mode == 'low' else (P >> (n - k)) & ((1 << k) - 1)
            c[key] = c.get(key, 0) + 1
    return c
def norm(c):
    keys = sorted(c); mu = sum(c.values()) / len(keys)
    return {a: (c[a] - mu) / math.sqrt(mu) for a in keys}
LO = int(sys.argv[3]); HI = int(sys.argv[4])
C = {n: norm(counts(n)) for n in range(LO, HI + 1)}
def corr(x, y):
    keys = [a for a in x if a in y]
    X = [x[a] for a in keys]; Y = [y[a] for a in keys]; N = len(keys)
    mx = sum(X) / N; my = sum(Y) / N
    sxy = sum((a - mx) * (b - my) for a, b in zip(X, Y)); sxx = sum((a - mx) ** 2 for a in X); syy = sum((b - my) ** 2 for b in Y)
    return sxy / math.sqrt(sxx * syy), N
for lag in (1, 2):
    print(k, mode, "lag", lag, ' '.join('(%d,%d)%.3f' % (n, n + lag, corr(C[n], C[n + lag])[0]) for n in range(LO, HI + 1 - lag)))
