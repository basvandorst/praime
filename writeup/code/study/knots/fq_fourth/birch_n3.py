# n = 3, d = 3: S_g(3) = -a_g (a_g^2 - 3q - 1)/3 with a_g = Frobenius trace of y^2 = g(x) (proved from L(u,chi_g) = 1 - a u + q u^2).
# Moments F_R(q) = sum_{g monic squarefree cubic} a_g^{2R} by exact point counts; fit polynomial (+ tau(q) term at R = 5).
import sys, numpy as np, json
from fractions import Fraction as F
from sympy import isprime, symbols, Poly, Rational, nsimplify
qs = [p for p in range(5, 72) if isprime(p)]
def tau(q):
    # Ramanujan tau via q-expansion of Delta
    N = q + 1; a = [0] * N; a[0] = 1
    for k in range(1, 60):
        e = k * (3 * k - 1) // 2; e2 = k * (3 * k + 1) // 2; s = -1 if k % 2 else 1
        if e >= N: break
        b = a[:]
        for i in range(N):
            if i + e < N: b[i + e] += s * a[i]
            if i + e2 < N: b[i + e2] += s * a[i]
        a = b
    # a now = prod (1-x^k) up to N; Delta = x * (prod)^24
    c = [0] * N; c[0] = 1
    for _ in range(24):
        nc = [0] * N
        for i, ci in enumerate(c):
            if ci:
                for j in range(N - i): nc[i + j] += ci * a[j]
        c = nc
    return c[q - 1]
rows = {}
for q in qs:
    chi = np.zeros(q, dtype=np.int64); chi[[(x * x) % q for x in range(1, q)]] = 1; chi[0] = 0; chi[(chi == 0) & (np.arange(q) != 0)] = -1
    b, c, d = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing='ij'); b = b.ravel(); c = c.ravel(); d = d.ravel()
    disc = (b * b * c * c - 4 * c ** 3 - 4 * b ** 3 * d - 27 * d * d + 18 * b * c * d) % q
    keep = disc != 0; b, c, d = b[keep], c[keep], d[keep]
    a = np.zeros(len(b), dtype=np.int64)
    for x in range(q): a -= chi[(x ** 3 + b * x * x + c * x + d) % q]
    vals, cnt = np.unique(a, return_counts=True)
    Fm = [sum(int(n_) * int(v) ** (2 * R) for v, n_ in zip(vals, cnt)) for R in range(0, 7)]
    S = [int(-v * (v * v - 3 * q - 1) // 3) for v in vals]; assert all((-v * (v * v - 3 * q - 1)) % 3 == 0 for v in vals)
    M2 = sum(int(n_) * s * s for s, n_ in zip(S, cnt)); M4 = sum(int(n_) * s ** 4 for s, n_ in zip(S, cnt))
    rows[q] = dict(ng=len(b), F=Fm, M2=M2, M4=M4, tau=tau(q))
    print(q, len(b), 'M2', M2, 'M4', M4, 'tau', tau(q), flush=True)
json.dump(rows, open('birch_rows.json', 'w'))
# fits
x = symbols('q')
def fit(points, deg):
    # exact Lagrange / linear solve with Fractions
    import sympy
    qs_, ys = zip(*points); A = sympy.Matrix([[F(qq) ** k for k in range(deg + 1)] for qq in qs_]); y = sympy.Matrix(ys)
    sol = A[:deg + 1, :].LUsolve(y[:deg + 1, :]); resid = A * sol - y
    return list(sol), list(resid)
for R in range(0, 7):
    pts = [(q, rows[q]['F'][R]) for q in qs]
    if R == 5:
        # fit F_5 + lam(q) tau(q) with lam quadratic: unknowns poly deg 8 (9) + 3 = 12
        import sympy
        A = sympy.Matrix([[F(q) ** k for k in range(9)] + [F(q) ** k * rows[q]['tau'] for k in range(3)] for q in qs]); y = sympy.Matrix([rows[q]['F'][5] for q in qs])
        sol = A[:12, :].LUsolve(y[:12, :]); resid = list(A * sol - y)
        print('R=5: poly coeffs', [str(s) for s in sol[:9]], 'tau coeffs (1,q,q^2):', [str(s) for s in sol[9:]], 'resid', resid)
    else:
        deg = R + 3
        sol, resid = fit(pts, deg); print('R=%d deg %d coeffs' % (R, deg), [str(s) for s in sol], 'resid', resid)
for key in ('M2', 'M4'):
    import sympy
    deg = 7 if key == 'M2' else 11
    A = sympy.Matrix([[F(q) ** k for k in range(deg + 1)] + ([F(q) ** k * rows[q]['tau'] for k in range(4)] if key == 'M4' else []) for q in qs]); y = sympy.Matrix([rows[q][key] for q in qs])
    m = A.shape[1]; sol = A[:m, :].LUsolve(y[:m, :]); resid = list(A * sol - y)
    print(key, 'coeffs', [str(s) for s in sol], 'resid', resid)
