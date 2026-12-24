# Fit M_12, M_14 (cubic family) = poly(q) + poly_1(q) tau(q) + poly_2(q) a16(q), exact rational linear algebra with hold-outs.
import json, sys, itertools
from sympy import Rational, Matrix, symbols, factor
pt = json.load(open(sys.argv[1]))['traces']
def tr(k, lab, q): return int(pt[str(k)][lab][str(q)])
rows = {}
for l in open('cubic_moments.out'):
    p = l.split(' ', 2); q = int(p[0]); rows[q] = [int(x) for x in p[2].strip()[1:-1].split(',')]
qs = sorted(rows); Q = symbols('q')
def fit(vals, deg, dtau, da16):
    cols = lambda q: [Rational(q) ** j for j in range(deg + 1)] + [Rational(q) ** j * tr(12, 'G1', q) for j in range(dtau + 1)] + [Rational(q) ** j * tr(16, 'G1', q) for j in range(da16 + 1)]
    nunk = deg + 1 + dtau + 1 + da16 + 1
    A = Matrix([cols(q) for q in qs[:nunk]]); bv = Matrix([vals[q] for q in qs[:nunk]])
    if A.det() == 0: return None
    sol = A.LUsolve(bv)
    if all(sum(c * s for c, s in zip(cols(q), sol)) == vals[q] for q in qs): return sol, len(qs) - nunk
    return None
for k, deg0 in ((5, 8), (6, 9), (7, 10)):   # M_10 (check), M_12, M_14
    vals = {q: rows[q][k - 1] for q in qs}; found = False
    for deg in range(deg0 - 1, deg0 + 2):
        for dtau in range(-1, 4):
            for da16 in range(-1, 3):
                if k < 7 and da16 >= 0: continue
                r = fit(vals, deg, dtau, da16)
                if r:
                    sol, held = r; P = sum(sol[j] * Q ** j for j in range(deg + 1)); Pt = sum(sol[deg + 1 + j] * Q ** j for j in range(dtau + 1)); Pa = sum(sol[deg + 2 + dtau + j] * Q ** j for j in range(da16 + 1))
                    print('M_%d = [%s] + [%s] tau(q) + [%s] a16(q)   (%d primes held out)' % (2 * k, factor(P), factor(Pt), factor(Pa), held)); found = True; break
            if found: break
        if found: break
    if not found: print('M_%d: no fit' % (2 * k))
