import math
def mobius(n):
    r, p, m = 1, 2, n
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            r = -r
        p += 1
    return -r if m > 1 else r
def load(n):
    lines = open(f'data/f3_{n}.txt').read().split()
    N, I, k = map(int, lines[:3]); cc = list(map(int, lines[3:]))
    exact = sum(mobius(d) * 3 ** (n // d) for d in range(1, n + 1) if n % d == 0) // n
    assert I == exact == sum(cc), (n, I, exact, sum(cc))
    return cc
C7 = {n: load(n) for n in range(2, 17)}
print('gate: I_3(n) matches the Moebius formula for n = 2..16')
def classes(n, k):
    cc = C7[n]; out = [0] * (3 ** k)
    for a, c in enumerate(cc): out[a % 3 ** k] += c
    return out
def dbl(a, k):
    r = 0
    for i in range(k):
        d = (a // 3 ** i) % 3
        r += ((2 * d) % 3) * 3 ** i
    return r
def corr(X, Y):
    N = len(X); mx = sum(X) / N; my = sum(Y) / N
    sxy = sum((a - mx) * (b - my) for a, b in zip(X, Y)); sxx = sum((a - mx) ** 2 for a in X); syy = sum((b - my) ** 2 for b in Y)
    return sxy / math.sqrt(sxx * syy)
PAIRS = {1: [(n, n + 1) for n in range(11, 16)], 2: [(n, n + 2) for n in range(11, 15)], 3: [(n, n + 3) for n in range(11, 14)]}
cells = 0; inside = 0; lag1_ok = True
for k in (5, 6, 7):
    keys = [a for a in range(3 ** k) if a % 3 != 0]
    D = sum(2 * 3 ** (j - 2) * (2 * j - 3) for j in range(2, k + 1))
    De = sum(2 * 3 ** (j - 2) * (j - 2) for j in range(2, k + 1))
    Z = {}
    for n in range(11, 17):
        c = classes(n, k); mu = sum(c[a] for a in keys) / len(keys)
        z = {a: (c[a] - mu) / math.sqrt(mu) for a in keys}
        Z[n] = ([z[a] for a in keys], [(z[a] + z[dbl(a, k)]) / 2 for a in keys], [(z[a] - z[dbl(a, k)]) / 2 for a in keys])
    for m in (1, 2, 3):
        N_m = -(3 ** (k - 1) - 3 ** m)
        preds = (N_m / (3 ** (m / 2) * D), N_m / (3 ** (m / 2) * De), 0.0)
        for part, name in enumerate(('full', 'even', 'odd')):
            vals = [corr(Z[a][part], Z[b][part]) for a, b in PAIRS[m]]
            mean = sum(vals) / len(vals)
            C = len(keys) if part == 0 else len(keys) / 2
            tol = 3 / math.sqrt(C * len(vals)) + 0.01
            ok = abs(mean - preds[part]) <= tol
            cells += 1; inside += ok
            if m == 1 and not ok: lag1_ok = False
            print('k=%d lag %d %-4s mean %+.4f pred %+.4f tol %.4f %s  vals %s' % (k, m, name, mean, preds[part], tol, 'IN' if ok else 'OUT', ' '.join('%+.3f' % v for v in vals)))
print('cells inside %d / %d, all lag-1 cells inside: %s' % (inside, cells, lag1_ok))
