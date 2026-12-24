import json, sympy
from fractions import Fraction as F
rows = {int(k): v for k, v in json.load(open('birch_rows.json')).items()}
qs = sorted(rows)
# correct tau via sympy-free product
def tau_list(N):
    c = [0] * (N + 1); c[0] = 1
    for k in range(1, N + 1):
        for _ in range(24):
            for i in range(N, k - 1, -1): c[i] -= c[i - k]
    return c  # Delta = x * prod -> tau(m) = c[m-1]
T = tau_list(80); tau = {q: T[q - 1] for q in qs}
print('tau check', tau[5], tau[7], tau[11])
def solve(cols, y):
    A = sympy.Matrix(cols); yv = sympy.Matrix(y); m = A.shape[1]
    sol = A[:m, :].LUsolve(yv[:m, :]); return [str(s) for s in sol], list(A * sol - yv)
for R in (5, 6):
    for extra in (0, 1):
        deg = R + 3
        cols = [[F(q) ** k for k in range(deg + 1)] + ([tau[q]] if extra else []) for q in qs]
        sol, res = solve(cols, [rows[q]['F'][R] for q in qs])
        print('R=%d tau=%d' % (R, extra), sol, 'maxres', max(abs(r) for r in res))
# M4: polynomial degree 9 + tau * (c0 + c1 q)
for taudeg in (0, 1, 2):
    cols = [[F(q) ** k for k in range(10)] + [F(q) ** k * tau[q] for k in range(taudeg + 1)] for q in qs]
    sol, res = solve(cols, [rows[q]['M4'] for q in qs]); print('M4 taudeg', taudeg, sol, 'maxres', max(abs(r) for r in res))
