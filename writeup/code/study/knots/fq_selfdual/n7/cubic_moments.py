# Moments M_{2k} = sum over monic squarefree cubics of a^{2k}, k = 1..7, a = -sum_c (g(c)/q), for primes 5..97.
import numpy as np, sys
from sympy import primerange, symbols, discriminant, Poly, lambdify
X, b, c, d = symbols('x b c d'); D3 = lambdify((b, c, d), discriminant(Poly(X**3 + b*X**2 + c*X + d, X)), 'numpy')
for q in primerange(5, 98):
    g = np.meshgrid(*([np.arange(q, dtype=np.int64)] * 3), indexing='ij'); co = [x.ravel() for x in g]; sf = (D3(*co) % q) != 0; co = [x[sf] for x in co]; n = co[0].size
    Lt = np.zeros(q, dtype=np.int64); Lt[(np.arange(1, q) ** 2) % q] = 1; Lt = np.where(np.arange(q) == 0, 0, 2 * Lt - 1)
    s = np.zeros(n, dtype=np.int64)
    for cc in range(q):
        v = np.ones(n, dtype=np.int64)
        for x in co: v = (v * cc + x) % q
        s += Lt[v]
    a = -s; hist = np.bincount(a - a.min()); vals = np.arange(a.min(), a.max() + 1)
    mom = [int(sum(int(h) * int(v) ** (2 * k) for h, v in zip(hist, vals))) for k in range(1, 8)]
    print(q, n, mom, flush=True)
