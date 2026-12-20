import math, sys
from agg import load

def solve3(A, b):
    import copy
    A = copy.deepcopy(A); b = list(b); n = len(b)
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[p] = A[p], A[i]; b[i], b[p] = b[p], b[i]
        for r in range(i + 1, n):
            f = A[r][i] / A[i][i]
            for c in range(i, n):
                A[r][c] -= f * A[i][c]
            b[r] -= f * b[i]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (b[i] - sum(A[i][c] * x[c] for c in range(i + 1, n))) / A[i][i]
    return x

d7 = load("ps7_pred.txt")[(1e7, 0)]
d8 = load("ps8_pred.txt")[(1e8, 0)]
d9 = load("ps9_pred.txt")[(1e9, 0)]
L = [math.log(1e7), math.log(1e8), math.log(1e9)]
Lt = math.log(1e10)
num_free = num_fix = den = 0.0
num9 = den9 = 0.0
for h, r9 in d9.items():
    rs = [d7[h]["r"], d8[h]["r"], r9["r"]]
    a, b, c = solve3([[1, 1 / l, 1 / l ** 2] for l in L], rs)
    free = a + b / Lt + c / Lt ** 2
    y = [r + 0.5 for r in rs]
    X = [[1 / l, 1 / l ** 2] for l in L]
    ata = [[sum(X[i][p] * X[i][q] for i in range(3)) for q in range(2)] for p in range(2)]
    aty = [sum(X[i][p] * y[i] for i in range(3)) for p in range(2)]
    det = ata[0][0] * ata[1][1] - ata[0][1] * ata[1][0]
    bb = (aty[0] * ata[1][1] - aty[1] * ata[0][1]) / det
    cc = (ata[0][0] * aty[1] - ata[1][0] * aty[0]) / det
    fix = -0.5 + bb / Lt + cc / Lt ** 2
    S = r9["S"]
    import math as m
    M10 = S * 1e10 / Lt ** 2
    num_free += free * M10; num_fix += fix * M10; den += M10
print("n_h=%d  lambda_HL(1e10) free-asymptote extrapolation %.4f   asymptote -1/2 fixed %.4f" % (len(d9), 1 + num_free / den, 1 + num_fix / den))
