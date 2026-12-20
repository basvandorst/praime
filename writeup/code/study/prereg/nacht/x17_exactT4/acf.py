import sys, math
exec(open('feat.py').read().split("base = ['1'")[0].replace("X = int(sys.argv[1]); fn = sys.argv[2]", "X = int(sys.argv[1]); fn = sys.argv[2]"))
names = ['1', 'L', 'L2', 'YX', 'F', 'm3']
G = [feats(i, names) for i in range(N)]
k = len(names); M = [[0.0] * k for _ in range(k)]; b = [0.0] * k
for i in range(N):
    y = R[i] / V[i]; g = G[i]
    for a in range(k):
        b[a] += g[a] * y
        for c in range(k): M[a][c] += g[a] * g[c]
beta = solve(M, b)
res = [R[i] / V[i] - sum(beta[a] * G[i][a] for a in range(k)) for i in range(N)]
m = sum(res) / N; v = sum((r - m) ** 2 for r in res) / N
for lag in [1, 2, 3, 4, 5, 6, 10, 15, 30, 105, 210, 1000]:
    c = sum((res[i] - m) * (res[i + lag] - m) for i in range(N - lag)) / (N - lag) / v
    print(lag, round(c, 3))
for q in [3, 5, 7]:
    for a in range(q):
        sel = [res[i] for i in range(N) if (X - 2 * J[i]) % q == a]
        print('Y mod', q, a, round(sum(sel) / len(sel), 3), len(sel))
seg = N // 16
print('by j segment', [round(sum(res[s*seg:(s+1)*seg]) / seg, 2) for s in range(16)])
print('sd by segment', [round(math.sqrt(sum(r*r for r in res[s*seg:(s+1)*seg]) / seg), 2) for s in range(16)])
for q in [3, 15, 105]:
    cls = {}
    for i in range(N): cls.setdefault(J[i] % q, []).append(res[i])
    within = sum(sum((r - sum(l)/len(l))**2 for r in l) for l in cls.values()) / N
    print('q', q, 'within var frac', round(within / v, 3))
    if q == 3:
        for a in sorted(cls): print(' j mod 3 =', a, round(sum(cls[a])/len(cls[a]), 3))
for s in range(4):
    lo, hi = s * N // 4, (s + 1) * N // 4
    print('quarter', s, [round(sum(res[i] for i in range(lo, hi) if J[i] % 3 == a) / max(1, sum(1 for i in range(lo, hi) if J[i] % 3 == a)), 2) for a in range(3)])
