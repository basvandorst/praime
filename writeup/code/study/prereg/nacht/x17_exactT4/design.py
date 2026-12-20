import sys, math
X = int(sys.argv[1]); fn = sys.argv[2]; K = int(sys.argv[3]) if len(sys.argv) > 3 else 2048
J = []; R = []; V = []
for l in open(fn):
    a = l.split(); J.append(int(a[0])); R.append(float(a[1])); V.append(float(a[2]))
N = len(J); half = X // 2 - 1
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
G = []
for j in J:
    Y = X - 2 * j; L = math.log(Y)
    F = sum(math.log(p) * p / (p - 1) ** 2 for p in oddprimes(j))
    G.append([1, L, L * L, Y / X, F, 1 if j % 3 == 0 else 0])
k = 6
def solve(M, b):
    n = len(b); a = [M[i][:] + [b[i]] for i in range(n)]
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(a[r][i])); a[i], a[piv] = a[piv], a[i]
        for r in range(n):
            if r != i:
                f = a[r][i] / a[i][i]
                for c in range(i, n + 1): a[r][c] -= f * a[i][c]
    return [a[i][n] / a[i][i] for i in range(n)]
M = [[0.0] * k for _ in range(k)]; b = [0.0] * k
for i in range(N):
    y = R[i] / V[i]; g = G[i]
    for a in range(k):
        b[a] += g[a] * y
        for c in range(k): M[a][c] += g[a] * g[c]
beta = solve(M, b)
E = [R[i] - V[i] * sum(beta[a] * G[i][a] for a in range(k)) for i in range(N)]
print('exact', sum(R))
def var_design(P, q, use_e=True):
    vals = E if use_e else R
    cells = {}
    for i in range(N):
        s = (J[i] - 1) * P // half
        cells.setdefault((s, J[i] % q), []).append(vals[i])
    nc = len(cells); n = K / nc
    if n < 2: return None
    tot = 0
    for l in cells.values():
        m = sum(l) / len(l); v = sum((x - m) ** 2 for x in l) / max(1, len(l) - 1)
        tot += len(l) ** 2 * v / n
    return math.sqrt(tot)
base = var_design(32, 1)
print('design A (32 strata, base GREG) se', '%.4e' % base)
for q in [1, 3, 15, 105]:
    out = []
    for P in [32, 64, 128, 256, 512, 1024]:
        v = var_design(P, q)
        out.append('-' if v is None else '%.3f' % (v / base))
    print('q', q, ' '.join(out))
