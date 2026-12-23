"""Fit the THEORY REMAINDER  T_{a,b}(q) = E/(q(q-1)) + product_locus - Eis - endoscopy - lifts  (w1_theory, NCUSP = 2)
with poly(q^0..q^{b+3}) + newform traces of all even weights 4..a+b+4 (levels 1, 2, 4; level-2 w_2-split) times q^j, j = 0..b+2,
+ level-2 Siegel (a-b, b+3) traces times q^j.  Shows what the b >= 1 conjectural terms miss."""
import sys, os, json, glob, re, itertools
import numpy as np
from sympy import Rational, Matrix
D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
sys.path.insert(0, D)
import w1_theory as W
qs = W.qs; Es = W.Es
HELD = int(os.environ.get('HELD', '3')); RMAX = int(os.environ.get('RMAX', '4'))
sieg = {}
for fn in glob.glob('/tmp/claude-1000/s/687288074341/scratchpad/dl_vdg/L2_j*_k*.json'):
    m = re.search(r'L2_j(\d+)_k(\d+)', fn); j, k = int(m.group(1)), int(m.group(2))
    try: entries = json.load(open(fn))
    except Exception: continue
    for e in entries:
        ch = e['character'].replace(' ', '')
        if ch in ('6', '5,1') and e.get('traces'): sieg[(j, k, ch)] = {int(t['q']): int(t['value']) for t in e['traces']}
def exact_check(y, cols):
    A = Matrix([[f(q) for f, _ in cols] for q in qs[:len(cols)]]); b = Matrix([y[q] for q in qs[:len(cols)]])
    try: sol = A.LUsolve(b)
    except Exception: return None
    if all(sum(sol[i] * f(q) for i, (f, _) in enumerate(cols)) == y[q] for q in qs[len(cols):]):
        return ' + '.join('(%s) %s' % (sol[i], lab) for i, (f, lab) in enumerate(cols) if sol[i] != 0)
def float_ok(yv, cols):
    M = np.array([[float(f(q)) for f, _ in cols] for q in qs]); sc = np.abs(M).max(0); sc[sc == 0] = 1
    sol, res, rk, sv = np.linalg.lstsq(M / sc, yv, rcond=None)
    return rk == len(cols) and np.abs(yv - (M / sc) @ sol).max() <= 1e-9 * max(1.0, np.abs(yv).max())
keys = sys.argv[1:]
for key in keys:
    a, b = map(int, key.split(',')); s = a + b
    m = W.branching(a, b)
    y = {q: Rational(int(Es[key][str(q)]), q * (q - 1)) + W.product_locus(a, b, q, m) - W.eis(a, b, q) - W.endo(a, b, q) - W.lifts(a, b, q) for q in qs}
    yv = np.array([float(y[q]) for q in qs])
    poly = [(lambda q, j=j: Rational(q) ** j, 'q^%d' % j) for j in range(0, b + 4)]
    hit = exact_check(y, poly)
    if hit: print('(%d,%d): T = POLY %s' % (a, b, hit), flush=True); continue
    cands = []
    for k in range(4, s + 5, 2):
        for N in (1, 2, 4):
            if W.dnew(k, N) == 0: continue
            for j in range(0, b + 3):
                cands.append(((lambda q, k=k, N=N, j=j: Rational(W.tnew(k, N, q)) * Rational(q) ** j), 't%d^(%d) q^%d' % (k, N, j)))
        if W.dsign(k, 1) and W.dsign(k, -1):
            for j in range(0, b + 3):
                cands.append(((lambda q, k=k, j=j: Rational(W.tsign(k, 1, q)) * Rational(q) ** j), 't%d^(2+) q^%d' % (k, j)))
    for (j, k, ch), tab in sieg.items():
        if j == a - b and k == b + 3:
            for e in range(0, b + 3):
                cands.append(((lambda q, tab=tab, e=e: Rational(tab[q]) * Rational(q) ** e), 'Sieg(%d,%d)[%s] q^%d' % (j, k, ch, e)))
    hit = None; tried = 0
    for r in range(1, RMAX + 1):
        for sub in itertools.combinations(cands, r):
            cols = poly + list(sub)
            if len(cols) > len(qs) - HELD: continue
            tried += 1
            if float_ok(yv, cols):
                hit = exact_check(y, cols)
                if hit: break
        if hit: break
    print('(%d,%d): %d candidates, %d tried: %s' % (a, b, len(cands), tried, ('T = ' + hit) if hit else 'NO FIT'), flush=True)
