import json, sys
from sympy import Rational, Matrix, symbols, factor
pt = json.load(open('/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/pari_traces.json'))['traces']
def tr(k, lab, q): return int(pt[str(k)][lab][str(q)])
rows = {}
for l in open('cubic_moments.out'):
    p = l.split(' ', 2); q = int(p[0]); rows[q] = [int(x) for x in p[2].strip()[1:-1].split(',')]
qs = sorted(rows); Q = symbols('q'); vals = {q: rows[q][6] for q in qs}
def cols(q, deg, dtau, da16):
    return [Rational(q) ** j for j in range(deg + 1)] + [Rational(q) ** j * tr(12, 'G1', q) for j in range(dtau + 1)] + [Rational(q) ** j * tr(16, 'G1', q) for j in range(da16 + 1)]
for deg in (10, 11, 12):
    for dtau in range(0, 6):
        for da16 in range(0, 5):
            nunk = deg + 1 + dtau + 1 + da16 + 1
            if nunk > len(qs) - 2: continue
            A = Matrix([cols(q, deg, dtau, da16) for q in qs[:nunk]]); bv = Matrix([vals[q] for q in qs[:nunk]])
            if A.det() == 0: continue
            sol = A.LUsolve(bv)
            if all(sum(c * s for c, s in zip(cols(q, deg, dtau, da16), sol)) == vals[q] for q in qs):
                P = sum(sol[j] * Q ** j for j in range(deg + 1)); Pt = sum(sol[deg + 1 + j] * Q ** j for j in range(dtau + 1)); Pa = sum(sol[deg + 2 + dtau + j] * Q ** j for j in range(da16 + 1))
                print('M_14 = [%s] + [%s] tau(q) + [%s] a16(q)   (%d held out)' % (factor(P), factor(Pt), factor(Pa), len(qs) - nunk)); sys.exit()
print('no fit')
