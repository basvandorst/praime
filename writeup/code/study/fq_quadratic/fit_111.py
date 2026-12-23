import sys, os, itertools, numpy as np
from sympy import Rational, Matrix
sys.path.insert(0, '.')
import w1_theory as W
from rule_test import endo_motive
qs = W.qs
key = sys.argv[1]; a, b = map(int, key.split(',')); m = W.branching(a, b)
y = {}
for q in qs:
    T = Rational(int(W.Es[key][str(q)]), q * (q - 1)) + W.product_locus(a, b, q, m) - W.eis(a, b, q) - W.endo(a, b, q) - W.lifts(a, b, q)
    y[q] = T - (q**(b + 1) - q) * endo_motive(a, b, q) - (1 - q) * W.SG02_full(a + b - 2, q) + (q - 1) * W.tnew(12, 1, q) * int(os.environ.get('TAUFIX', '1'))
yv = np.array([float(y[q]) for q in qs])
poly = [(lambda q, j=j: Rational(q) ** j, 'q^%d' % j) for j in range(0, b + 4)]
cands = []
for k in (8, 10, 12, 14, 16):
    for N in (1, 2, 4):
        if W.dnew(k, N) == 0: continue
        for j in range(0, b + 3):
            cands.append(((lambda q, k=k, N=N, j=j: Rational(W.tnew(k, N, q)) * Rational(q) ** j), 't%d^(%d) q^%d' % (k, N, j)))
    if W.dsign(k, 1) and W.dsign(k, -1):
        for j in range(0, b + 3):
            cands.append(((lambda q, k=k, j=j: Rational(W.tsign(k, 1, q)) * Rational(q) ** j), 't%d^(2+) q^%d' % (k, j)))
def exact_check(cols):
    A = Matrix([[f(q) for f, _ in cols] for q in qs[:len(cols)]]); bb = Matrix([y[q] for q in qs[:len(cols)]])
    try: sol = A.LUsolve(bb)
    except Exception: return None
    if all(sum(sol[i] * f(q) for i, (f, _) in enumerate(cols)) == y[q] for q in qs[len(cols):]):
        return ' + '.join('(%s) %s' % (sol[i], lab) for i, (f, lab) in enumerate(cols) if sol[i] != 0)
def float_ok(cols):
    M = np.array([[float(f(q)) for f, _ in cols] for q in qs]); sc = np.abs(M).max(0); sc[sc == 0] = 1
    sol, res, rk, sv = np.linalg.lstsq(M / sc, yv, rcond=None)
    return rk == len(cols) and np.abs(yv - (M / sc) @ sol).max() <= 1e-9 * max(1.0, np.abs(yv).max())
print('y2 values:', [int(y[q]) for q in qs[:8]])
hit = None
for r in range(0, int(os.environ.get('RMAX', '4')) + 1):
    for sub in itertools.combinations(cands, r):
        cols = poly + list(sub)
        if len(cols) > len(qs) - 3: continue
        if float_ok(cols):
            hit = exact_check(cols)
            if hit: break
    if hit: break
print(key, 'HIT:' if hit else 'NO FIT', hit)
