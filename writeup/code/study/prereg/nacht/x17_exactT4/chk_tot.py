import math, sys
X = int(sys.argv[1])
tot = {}; beta = {}
for l in open(sys.argv[2]):
    a = l.split()
    if a[0] == 'tot2': tot[int(a[1])] = float(a[2]); beta[int(a[1])] = float(a[4])
def F_of(j):
    m = j
    while m % 2 == 0: m //= 2
    f = 0; p = 3
    while p * p <= m:
        if m % p == 0:
            f += math.log(p) * p / (p - 1) ** 2
            while m % p == 0: m //= p
        p += 2
    if m > 1: f += math.log(m) * m / (m - 1) ** 2
    return f
def g2(j):
    Y = X - 2 * j; L = math.log(Y); u = 2 * Y / X - 1; F = F_of(j)
    P = [1, u]
    for d in range(2, 7): P.append(((2 * d - 1) * u * P[d - 1] - (d - 1) * P[d - 2]) / d)
    g = [L, L * L, F, F * L] + P
    for p in (3, 5, 7):
        ind = 1 if j % p == 0 else 0
        g += [ind * q for q in P]
    return g
T = [0.0] * 32; ex = 0; model_full = 0
for l in open(sys.argv[3]):
    a = l.split(); j = int(a[0]); r = float(a[1]); v = float(a[2])
    g = g2(j)
    for k in range(32): T[k] += v * g[k]
    ex += r
for k in range(32): print(k, '%.10e %.10e rel %.2e' % (tot[k], T[k], tot[k] / T[k] - 1 if T[k] else 0))
print('sum beta*(tot-T)', sum(beta[k] * (tot[k] - T[k]) for k in range(32)))
