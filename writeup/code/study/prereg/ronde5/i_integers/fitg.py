import math, sys

def lstsq(X, y):
    n = len(X[0])
    A = [[sum(r[i] * r[j] for r in X) for j in range(n)] for i in range(n)]
    b = [sum(r[i] * v for r, v in zip(X, y)) for i in range(n)]
    for i in range(n):
        piv = A[i][i]
        for j in range(i + 1, n):
            f = A[j][i] / piv
            for c in range(i, n):
                A[j][c] -= f * A[i][c]
            b[j] -= f * b[i]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (b[i] - sum(A[i][c] * x[c] for c in range(i + 1, n))) / A[i][i]
    return x

rows = {}
for line in open(sys.argv[1]):
    h, K, g, s = line.split()
    rows.setdefault(int(h), []).append((int(K), float(g), float(s)))
kmin = float(sys.argv[2]) if len(sys.argv) > 2 else 1e3
for h, data in rows.items():
    d = [(math.log(K), g) for K, g, s in data if K >= kmin]
    S = data[0][2]
    free = lstsq([[L * L, L, 1] for L, g in d], [g for L, g in d])
    fixed = lstsq([[L, 1] for L, g in d], [g + L * L / (4 * S) for L, g in d])
    print(h, "S=%.4f" % S, "free c2=%.4f c1=%.3f c0=%.2f" % tuple(free), " pred c2=%.4f" % (-1 / (4 * S)), " fixed-c2 c1=%.3f c0=%.2f" % tuple(fixed))
