# Decomposition of the type-31 quadruple sum by the Möbius index a (k = a^2 b): Q31(c) = sum_a mu(a) N_a(c) / W(c),
#   N_a(c) = sum_{b = c mod 4} Phi(a^2 b / M) e3(A_b^{(a)}) B_b^{(a)},  A_b^{(a)} = sum_{p in A, p not | a} (p/b) (Jacobi), B likewise with the class sign,
#   W(c) = sum_a mu(a) sum_{b = c mod 4} Phi(a^2 b / M)   (= weighted count of squarefree k = c mod 4).
# Also the square-b part of N_1 (b = j^2) as the deterministic check.  Primes <= X; P = 1999, u = 1.6.  argv: X
import sys, math, numpy as np; from sympy import primerange, mobius
X = int(sys.argv[1]); P0 = 2000; u = 1.6
Q = np.array(list(primerange(3, P0 + 1))); P = Q[-1]; M = P ** u; Qx = Q[Q <= X]; A = Qx[Qx % 4 == 1]; B = Qx[Qx % 4 == 3]
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Qx}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
AM = int(math.sqrt(7.5 * M)) + 1
res = {}; Wc = {1: 0.0, 3: 0.0}
for a in range(1, AM + 1, 2):
    mu = int(mobius(a))
    if mu == 0: continue
    BM = int(7.5 * M / (a * a)) + 1; b = np.arange(1, BM + 1, 2); w = (a * a * b / M) ** 4 * np.exp(-(a * a * b / M) ** 2 / 2); epsb = np.where(b % 4 == 1, 1.0, -1.0)
    Ab = np.zeros(len(b)); PA = np.zeros(len(b)); Bb = np.zeros(len(b))
    for p in A:
        if a % p == 0: continue
        v = tabs[int(p)][b % p].astype(float); Ab += v; PA += (v != 0)
    for q in B:
        if a % q == 0: continue
        Bb += tabs[int(q)][b % q].astype(float) * epsb
    e3 = Ab**3 - 3 * Ab * PA + 2 * Ab; issq = np.array([math.isqrt(int(x))**2 == x for x in b]) if a <= 7 else None
    for c in (1, 3):
        m = b % 4 == c; Wc[c] += mu * w[m].sum()
        res.setdefault(a, {})[c] = (mu * (w[m] * e3[m] * Bb[m]).sum(), mu * (w[m & issq] * e3[m & issq] * Bb[m & issq]).sum() if a <= 7 else float('nan'))
print('X = %d, P = %d, u = %.2f, Möbius indices to %d' % (X, P, u, AM))
for c in (1, 3):
    tot = sum(res[a][c][0] for a in res) / Wc[c]
    print('class %d: Q31 = %+.3f (exact from quad_X: %s)' % (c, tot, '+9.8' if c == 1 else '+7.2'))
    cum = 0.0
    for a in sorted(res):
        cum += res[a][c][0] / Wc[c]
        if a <= 15 or a in (21, 33, 51, 105, 201, 501, 1001) or a == max(res): print('   a = %4d: contribution %+.3f (square-b part %s), cumulative %+.3f' % (a, res[a][c][0] / Wc[c], ('%+.3f' % (res[a][c][1] / Wc[c])) if a <= 7 else 'n/a', cum))
    small = sum(res[a][c][0] for a in res if a <= 7) / Wc[c]; print('   sum a <= 7: %+.3f ; sum a > 7: %+.3f' % (small, tot - small))
