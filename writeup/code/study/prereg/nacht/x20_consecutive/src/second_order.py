import sys, math
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x20_consecutive/src")
from analyze import *
from corr import corrected

def solve(A, b):
    n = len(A[0])
    M = [[sum(A[r][i] * A[r][j] for r in range(len(A))) for j in range(n)] + [sum(A[r][i] * b[r] for r in range(len(A)))] for i in range(n)]
    for i in range(n):
        piv = M[i][i]
        for j in range(i, n + 1):
            M[i][j] /= piv
        for k in range(n):
            if k != i:
                f = M[k][i]
                for j in range(i, n + 1):
                    M[k][j] -= f * M[i][j]
    return [M[i][n] for i in range(n)]

models = {23: parse_model(f"{BASE}/data/model_z23.txt")}
Ls = sorted(models[23])
for q in [3, 4, 5, 8]:
    cells = [(1, 1)] if q in (3, 4) else [(1, 1), (1, 2), (1, 3), (1, 4), (4, 1)] if q == 5 else [(1, 1), (1, 3), (1, 5)]
    for key in cells:
        ys, A = [], []
        for L in Ls:
            dC = corrected([23], models, q, L)[23][0]
            r = dC[key] - los1(q, L)[key]
            LL = math.log(L)
            ys.append(r)
            A.append([(LL / L) ** 2, LL / L ** 2, 1 / L ** 2])
        c = solve(A, ys)
        res = max(abs(sum(A[i][j] * c[j] for j in range(3)) - ys[i]) for i in range(len(ys)))
        print(f"q={q} {key}: HLc - LOS1 ~ {c[0]:+.3f} (LL/L)^2 {c[1]:+.3f} LL/L^2 {c[2]:+.3f} /L^2   max fit resid {res:.1e}   residual at L=34.5: {ys[Ls.index(min(Ls, key=lambda t: abs(t-34.539)))]:+.5f}")
