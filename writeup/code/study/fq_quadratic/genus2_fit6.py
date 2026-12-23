"""Fit R_{a,b}(q) = E_{a,b}/(q(q-1)) + product_locus(a,b,q)  (Kunneth terms of A_{1,1}(w1) subtracted exactly, see w1_theory.py)
with: Laurent-free polynomial q^0..q^{b+2+ceil} , single newform traces t_k^{(N)} q^j (k in {a-b+2, a+b+4, b+2, a+3} even, N in 1,2,4, j = 0..b+2),
level-2 Siegel traces of weight (a-b, b+3), characters s[6], s[5,1], times q^j (j = 0..b+2).  Exact on all primes with >= HELD held out."""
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

maxsum = int(sys.argv[1]) if len(sys.argv) > 1 else 10
only = sys.argv[2:] 
for s in range(0, maxsum + 1, 2):
    for b in range(0, s // 2 + 1):
        a = s - b; key = '%d,%d' % (a, b)
        if key not in Es or (only and key not in only): continue
        m = W.branching(a, b)
        y = {q: Rational(int(Es[key][str(q)]), q * (q - 1)) + W.product_locus(a, b, q, m) for q in qs}
        yv = np.array([float(y[q]) for q in qs])
        pdeg = max(b + 3, 4) if s >= 4 else 5
        poly = [(lambda q, j=j: Rational(q) ** j, 'q^%d' % j) for j in range(0, pdeg)]
        hit = exact_check(y, poly) if len(poly) <= len(qs) - HELD else None
        if hit: print('(%d,%d): R = POLY %s' % (a, b, hit), flush=True); continue
        cands = []
        for k in sorted(set(x for x in (a - b + 2, a + b + 4, b + 2, a + 3) if x % 2 == 0 and x >= 4)):
            for N in (1, 2, 4):
                if W.dnew(k, N) == 0: continue
                for j in range(0, b + 3):
                    cands.append(((lambda q, k=k, N=N, j=j: Rational(W.tnew(k, N, q)) * Rational(q) ** j), 't%d^(%d) q^%d' % (k, N, j)))
            if W.dsign(k, 1) and W.dsign(k, -1):
                for sg in (1, -1):
                    for j in range(0, b + 3):
                        cands.append(((lambda q, k=k, sg=sg, j=j: Rational(W.tsign(k, sg, q)) * Rational(q) ** j), 't%d^(2%s) q^%d' % (k, '+' if sg > 0 else '-', j)))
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
        print('(%d,%d): %d candidates, %d tried: %s' % (a, b, len(cands), tried, ('R = ' + hit) if hit else 'NO FIT'), flush=True)
