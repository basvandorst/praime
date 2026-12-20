import sys, math
X = int(sys.argv[1]); fn = sys.argv[2]
rows = [l.split() for l in open(fn)]
J = [int(r[0]) for r in rows]; R = [float(r[1]) for r in rows]; V = [float(r[2]) for r in rows]
N = len(J)
def oddprimes(m):
    while m % 2 == 0: m //= 2
    ps = []; p = 3
    while p * p <= m:
        if m % p == 0:
            ps.append(p)
            while m % p == 0: m //= p
        p += 2
    if m > 1: ps.append(m)
    return ps
PS = [oddprimes(j) for j in J]
def feats(i, names):
    j = J[i]; Y = X - 2 * j; L = math.log(Y); ps = PS[i]
    F = sum(math.log(p) * p / (p - 1) ** 2 for p in ps)
    d = {'1': 1, 'L': L, 'L2': L * L, 'YX': Y / X, 'F': F, 'm3': 1 if j % 3 == 0 else 0,
         'r3': 1 if j % 3 == 1 else 0, 'r5a': 1 if j % 5 == 0 else 0,
         'm7': 1 if j % 7 == 0 else 0, 'm11': 1 if j % 11 == 0 else 0, 'm13': 1 if j % 13 == 0 else 0,
         'G': sum(math.log(p) / p for p in ps), 'H': sum(math.log(p) ** 2 / p ** 2 for p in ps),
         'LF': L * F, 'iY': X / Y, 'om': len(ps), 'K': sum(1.0 / p for p in ps),
         'y3': 1 if (X - 2 * j) % 3 == 0 else 0, 'y5': 1 if (X - 2 * j) % 5 == 0 else 0,
         'y7': 1 if (X - 2 * j) % 7 == 0 else 0,
         'sl': math.sqrt(Y) / L}
    return [d[n] for n in names]
def solve(M, b):
    n = len(b); a = [M[i][:] + [b[i]] for i in range(n)]
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(a[r][i])); a[i], a[piv] = a[piv], a[i]
        for r in range(n):
            if r != i:
                f = a[r][i] / a[i][i]
                for k in range(i, n + 1): a[r][k] -= f * a[i][k]
    return [a[i][n] / a[i][i] for i in range(n)]
def evaluate(names):
    G = [feats(i, names) for i in range(N)]
    k = len(names); M = [[0.0] * k for _ in range(k)]; b = [0.0] * k
    for i in range(N):
        y = R[i] / V[i]; g = G[i]
        for a in range(k):
            b[a] += g[a] * y
            for c in range(k): M[a][c] += g[a] * g[c]
    beta = solve(M, b)
    NS = 32; half = X // 2 - 1; tot = 0.0; ssr = 0
    for s in range(NS):
        lo = 1 + half * s // NS; hi = 1 + half * (s + 1) // NS
        es = []
        for i in range(lo - 1, hi - 1):
            pred = sum(beta[a] * G[i][a] for a in range(k))
            es.append(R[i] - V[i] * pred); ssr += (R[i] / V[i] - pred) ** 2
        m = sum(es) / len(es); var = sum((e - m) ** 2 for e in es) / (len(es) - 1)
        tot += len(es) ** 2 * var / 64.0
    return math.sqrt(ssr / N), math.sqrt(tot)
base = ['1', 'L', 'L2', 'YX', 'F', 'm3']
print('d4_exact', sum(R))
r0 = evaluate(base); print('base', r0)
for extra in sys.argv[3:]:
    names = base + extra.split(',')
    r = evaluate(names); print(extra, '%.4f %.4e ratio %.3f' % (r[0], r[1], r[1] / r0[1]))
