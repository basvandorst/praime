import json, sympy, itertools
from fractions import Fraction as F
rows = {int(k): v for k, v in json.load(open('birch_rows.json')).items()}; qs = sorted(rows)
def tau_list(N):
    c = [0] * (N + 1); c[0] = 1
    for k in range(1, N + 1):
        for _ in range(24):
            for i in range(N, k - 1, -1): c[i] -= c[i - k]
    return c
T = tau_list(80); tau = {q: T[q - 1] for q in qs}
# brute force F_R at q=5,7 in pure python
for q in (5, 7):
    chi = {x: 0 for x in range(q)}
    for x in range(1, q): chi[(x * x) % q] = 1
    for x in range(1, q):
        if chi[x] == 0: chi[x] = -1
    Fm = [0] * 7; ng = 0
    for b, c, d in itertools.product(range(q), repeat=3):
        g = [d, c, b, 1]
        # squarefree: gcd(g, g') trivial -> use discriminant
        disc = (b * b * c * c - 4 * c ** 3 - 4 * b ** 3 * d - 27 * d * d + 18 * b * c * d) % q
        if disc == 0: continue
        ng += 1; a = -sum(chi[(x ** 3 + b * x * x + c * x + d) % q] for x in range(q))
        for R in range(7): Fm[R] += a ** (2 * R)
    print(q, ng, Fm, 'stored', rows[q]['F'])
def solve(cols, y):
    A = sympy.Matrix(cols); yv = sympy.Matrix(y); m = A.shape[1]
    sol = A[:m, :].LUsolve(yv[:m, :]); return [str(s) for s in sol], list(A * sol - yv)
for R in (5, 6):
    for tdeg in (1, 2):
        for deg in (R + 2, R + 3, R + 4):
            cols = [[F(q) ** k for k in range(deg + 1)] + [F(q) ** k * tau[q] for k in range(tdeg + 1)] for q in qs]
            sol, res = solve(cols, [rows[q]['F'][R] for q in qs]); print('R=%d deg=%d taudeg=%d' % (R, deg, tdeg), sol, 'maxres', max(abs(r) for r in res))
