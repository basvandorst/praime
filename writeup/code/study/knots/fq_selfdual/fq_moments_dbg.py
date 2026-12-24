import numpy as np, sys
from sympy import primerange, symbols, Rational, Matrix, factor, discriminant, Poly, lambdify
X, b, c, d = symbols('x b c d'); D3 = lambdify((b, c, d), discriminant(Poly(X**3 + b*X**2 + c*X + d, X)), 'numpy')
def tau_list(N):
    cc = [0] * (N + 1); cc[1] = 1
    for n in range(1, N + 1):
        for _ in range(24):
            for k in range(N, n - 1, -1): cc[k] -= cc[k - n]
    return cc
TAU = tau_list(60); print('tau(2..7) =', TAU[2:8], '(expect -24, 252, -1472, 4830, -6048, -16744)')
rows = {}
for q in primerange(5, 48):
    g = np.meshgrid(*([np.arange(q, dtype=np.int64)] * 3), indexing='ij'); co = [x.ravel() for x in g]; sf = (D3(*co) % q) != 0; co = [x[sf] for x in co]; n = co[0].size
    Lt = np.zeros(q, dtype=np.int64); Lt[(np.arange(1, q) ** 2) % q] = 1; Lt = np.where(np.arange(q) == 0, 0, 2 * Lt - 1)
    s = np.zeros(n, dtype=np.int64)
    for cc in range(q):
        v = np.ones(n, dtype=np.int64)
        for x in co: v = (v * cc + x) % q
        s += Lt[v]
    a = (-s).astype(object); rows[q] = [sum(int(x) ** (2 * k) for x in a) for k in range(1, 6)]
    print(q, n, rows[q], flush=True)
qs = sorted(rows); qq = symbols('q')
for k in range(5):
    pts = [(p, rows[p][k]) for p in qs]
    done = False
    for use_tau in (False, True):
        for deg in range(2, k + 5):
            nunk = deg + 1 + use_tau
            A = Matrix([[Rational(p) ** j for j in range(deg + 1)] + ([TAU[p]] if use_tau else []) for p, v in pts[:nunk]]); bv = Matrix([v for p, v in pts[:nunk]])
            if A.det() == 0: continue
            sol = A.LUsolve(bv)
            if all(sum(sol[j] * p ** j for j in range(deg + 1)) + (sol[deg + 1] * TAU[p] if use_tau else 0) == v for p, v in pts):
                print('M_%d = %s%s  [deg %d, %d held out]' % (2 * (k + 1), factor(sum(sol[j] * qq ** j for j in range(deg + 1))), ' + (%s) tau(q)' % sol[deg + 1] if use_tau else '', deg, len(pts) - nunk)); done = True; break
        if done: break
    if not done: print('M_%d: no fit' % (2 * (k + 1)))
