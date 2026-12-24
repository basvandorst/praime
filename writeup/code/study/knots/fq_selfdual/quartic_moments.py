import numpy as np, sys
from sympy import primerange, symbols, discriminant, Poly, lambdify
X, b, c, d, e = symbols('x b c d e'); D4 = lambdify((b, c, d, e), discriminant(Poly(X**4 + b*X**3 + c*X**2 + d*X + e, X)), 'numpy')
for q in primerange(5, int(sys.argv[1])):
    tot = [0] * 6; n = 0
    for b0 in range(q):   # chunk over the x^3 coefficient
        g = np.meshgrid(*([np.arange(q, dtype=np.int64)] * 3), indexing='ij'); co = [np.full(q ** 3, b0, dtype=np.int64)] + [x.ravel() for x in g]
        sf = (D4(*co) % q) != 0; co = [x[sf] for x in co]; m = co[0].size; n += m
        Lt = np.zeros(q, dtype=np.int64); Lt[(np.arange(1, q) ** 2) % q] = 1; Lt = np.where(np.arange(q) == 0, 0, 2 * Lt - 1)
        s = np.zeros(m, dtype=np.int64)
        for cc in range(q):
            v = np.ones(m, dtype=np.int64)
            for x in co: v = (v * cc + x) % q
            s += Lt[v]
        a = -1 - s
        vals, cnt = np.unique(a, return_counts=True)
        for k in range(1, 6): tot[k] += sum(int(v) ** (2 * k) * int(cn) for v, cn in zip(vals, cnt))
        tot[0] += int(cnt.sum())
    print(q, n, tot[1:], flush=True)
