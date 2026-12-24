import json, sympy
from fractions import Fraction as F
rows = {int(k): v for k, v in json.load(open('birch_rows.json')).items()}; qs = sorted(rows)
def tau_list(N):
    c = [0] * (N + 1); c[0] = 1
    for k in range(1, N + 1):
        for _ in range(24):
            for i in range(N, k - 1, -1): c[i] -= c[i - k]
    return c
T = tau_list(80); tau = {q: T[q - 1] for q in qs}
def solve(cols, y):
    A = sympy.Matrix(cols); yv = sympy.Matrix(y); m = A.shape[1]
    sol = A[:m, :].LUsolve(yv[:m, :]); return [str(s) for s in sol], list(A * sol - yv)
x = sympy.symbols('q')
for R in (6,):
    for tdeg in (3,):
        cols = [[F(q) ** k for k in range(R + 3)] + [F(q) ** k * tau[q] for k in range(tdeg + 1)] for q in qs]
        sol, res = solve(cols, [rows[q]['F'][R] for q in qs]); print('R=%d taudeg=%d' % (R, tdeg), sol, 'maxres', max(abs(r) for r in res))
        poly = sum(sympy.Rational(s) * x ** k for k, s in enumerate(sol[:R + 3])); tp = sum(sympy.Rational(s) * x ** k for k, s in enumerate(sol[R + 3:]))
        print('F_6 =', sympy.factor(poly), ' + tau *', sympy.factor(tp))
for key, deg in (('M2', 7), ('M4', 10)):
    cols = [[F(q) ** k for k in range(deg + 1)] + ([F(q) ** k * tau[q] for k in range(4)] if key == 'M4' else []) for q in qs]
    sol, res = solve(cols, [rows[q][key] for q in qs]); print(key, sol, 'maxres', max(abs(r) for r in res))
    poly = sum(sympy.Rational(s) * x ** k for k, s in enumerate(sol[:deg + 1])); tp = sum(sympy.Rational(s) * x ** k for k, s in enumerate(sol[deg + 1:]))
    print(key, '=', sympy.factor(poly), ' + tau *', sympy.factor(tp))
# also assemble M4 from F_R closed forms and compare to data at all q, and the q=3 data (M4(3,3)=2024, M2=152)
F0 = x**3 - x**2; F1 = x**4 - x**3 - x**2 + x; F2 = 2*x**5 - 2*x**4 - 3*x**3 + 2*x**2 + x; F3 = 5*x**6 - 5*x**5 - 9*x**4 + 4*x**3 + 4*x**2 + x
F4 = 14*x**7 - 14*x**6 - 28*x**5 + 8*x**4 + 13*x**3 + 6*x**2 + x
t = sympy.symbols('tau')
F5 = 42*x**8 - 42*x**7 - 90*x**6 + 15*x**5 + 40*x**4 + 26*x**3 + 8*x**2 + x - x*(x-1)*t
M2f = sympy.expand((F3 - 2*(3*x+1)*F2 + (3*x+1)**2*F1) / 9); print('M2 from F:', sympy.factor(M2f))
print('M2 at q=3:', M2f.subs(x, 3), '(data 152)')
