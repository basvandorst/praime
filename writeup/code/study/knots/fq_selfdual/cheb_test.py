import numpy as np
from sympy import primerange, chebyshevu, symbols, expand, Poly, Rational
def tau_list(N):
    cc = [0] * (N + 1); cc[1] = 1
    for n in range(1, N + 1):
        for _ in range(24):
            for k in range(N, n - 1, -1): cc[k] -= cc[k - n]
    return cc
TAU = tau_list(110); x, a, p = symbols('x a p')
for w in (12, 14, 16):
    m = w - 2; Pw = expand(p ** (m // 2) * chebyshevu(m, a / (2 * p ** Rational(1, 2))))  # polynomial in a, p
    print('w =', w, 'P_w =', Pw)
    for q in primerange(5, 60):
        A, B = np.meshgrid(np.arange(q), np.arange(q), indexing='ij'); A = A.ravel(); B = B.ravel(); ns = (4 * A ** 3 + 27 * B ** 2) % q != 0; A = A[ns]; B = B[ns]
        Lt = np.zeros(q, dtype=np.int64); Lt[(np.arange(1, q) ** 2) % q] = 1; Lt = np.where(np.arange(q) == 0, 0, 2 * Lt - 1)
        s = np.zeros(A.size, dtype=np.int64)
        for xx in range(q): s += Lt[(xx ** 3 + A * xx + B) % q]
        vals = {}
        for t in set((-s).tolist()): vals[t] = int(Pw.subs({a: t, p: q}))
        tot = sum(vals[t] for t in (-s).tolist())
        print('  q=%2d  sum_(A,B) P_w(a)/(q-1) = %s   tau(q) = %d   sum/(q-1) + tau = %s' % (q, Rational(tot, q - 1), TAU[q] if w == 12 else 0, Rational(tot, q - 1) + (TAU[q] if w == 12 else 0)))
    break
