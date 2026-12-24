"""Loop 15 (registered 24 Dec 01:20 UTC, before any fit at a+b >= 16): the twisted dictionary at a+b = 16..22.
Prediction P1: for a > b >= 1 the remainder T = E/(q(q-1)) + product^tw - Eis - Endo - Lift equals
               -(sum of traces of all genuine (non-lift) level-2 Siegel forms of weight (j,k) = (a-b, b+3) with S_6-character s[6] or s[5,1]),
               i.e. coefficient -1 per such form and 0 for every other character (the S_5-invariant part), with no other term.
Prediction P2: for b = 0 the same (Result A pattern continues).
For a = b (no prediction): fit T + Siegel on {1, L^j, a_{2b+4}, t_{2b+4}}.
Usage: fit22.py SMIN SMAX  (sums a+b in [SMIN, SMAX]); needs genus2_local_E.json with these systems and pari_traces.json to weight a+b+4."""
import sys, json, glob, re
from sympy import Rational, Matrix
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W
SMIN, SMAX = int(sys.argv[1]), int(sys.argv[2])
qs = W.qs
# all genuine level-2 forms by (j, k) and character
sieg = {}
for fn in glob.glob('/tmp/claude-1000/s/687288074341/scratchpad/dl_vdg/L2_j*_k*.json'):
    j, k = map(int, re.findall(r'j(\d+)_k(\d+)', fn)[0])
    try: entries = json.load(open(fn))
    except Exception: continue
    for e in entries:
        if int(e.get('dimNonLift', 0)) > 0 and e.get('traces'):
            ch = e['character'].replace(' ', '')
            sieg.setdefault((j, k), {})[ch] = {int(t['q']): int(t['value']) for t in e['traces']}
def inv_part(j, k, q):   # S_5-invariant genuine part: characters '6' and '5,1'
    return sum(v.get(q, 0) for ch, v in sieg.get((j, k), {}).items() if ch in ('6', '5,1'))
def fit(y, cols):
    n = len(cols)
    if n > len(qs): return None, 'unknowns %d > primes %d' % (n, len(qs))
    A = Matrix([[c(q) for c, _ in cols] for q in qs[:n]]); bv = Matrix([y[q] for q in qs[:n]])
    try: sol = A.LUsolve(bv)
    except Exception: return None, 'singular'
    ok = all(sum(sol[i] * c(q) for i, (c, _) in enumerate(cols)) == y[q] for q in qs[n:])
    return ok, ' + '.join('(%s) %s' % (sol[i], lab) for i, (c, lab) in enumerate(cols) if sol[i] != 0) + '  [%d held out]' % (len(qs) - n)
npass = nfail = 0
for s in range(SMIN, SMAX + 1, 2):
    for b in range(0, s // 2 + 1):
        a = s - b; key = '%d,%d' % (a, b)
        if key not in W.Es: print(key, 'no data'); continue
        m = W.branching(a, b)
        missing = [q for q in qs if sieg.get((a - b, b + 3)) and any(q not in v for v in sieg[(a - b, b + 3)].values())]
        T = {}
        for q in qs:
            T[q] = Rational(int(W.Es[key][str(q)]), q * (q - 1)) + W.product_locus(a, b, q, m) - W.eis(a, b, q) - W.endo(a, b, q) - W.lifts(a, b, q) + inv_part(a - b, b + 3, q)
        chars = {ch: 'nonlift' for ch in sieg.get((a - b, b + 3), {})}
        if a > b:
            zero = all(T[q] == 0 for q in qs)
            if zero: npass += 1
            else: nfail += 1
            print('(%2d,%2d) (j,k)=(%2d,%2d) genuine chars %s : %s' % (a, b, a - b, b + 3, sorted(chars) or '-', 'P1 PASS (T = 0 on %d primes)' % len(qs) if zero else 'P1 FAIL: T(3) = %s, T(7) = %s' % (T[3], T[7])), flush=True)
            if not zero:
                k2 = a + b + 4
                cols = [(lambda q, j=j: Rational(q)**j, 'q^%d' % j) for j in range(0, b + 4)]
                for lab, f in (('a%d' % k2, lambda q, k2=k2: W.tnew(k2, 1, q)), ('t%d' % k2, lambda q, k2=k2: W.tnew(k2, 2, q)), ('t%dp' % k2, lambda q, k2=k2: W.tsign(k2, 1, q)), ('t%dm' % k2, lambda q, k2=k2: W.tsign(k2, -1, q))):
                    for j in range(0, b + 2): cols.append((lambda q, f=f, j=j: Rational(f(q)) * Rational(q)**j, '%s q^%d' % (lab, j)))
                for ch, v in sieg.get((a - b, b + 3), {}).items():
                    if ch not in ('6', '5,1'): cols.append((lambda q, v=v: Rational(v.get(q, 0)), 'S[%s]' % ch))
                ok, txt = fit(T, cols); print('        diagnostic fit:', ok, txt[:300], flush=True)
        else:
            k2 = 2 * b + 4
            cols = [(lambda q, j=j: Rational(q)**j, 'q^%d' % j) for j in range(0, b + 4)]
            cols += [(lambda q: Rational(W.tnew(k2, 1, q)), 'a%d' % k2), (lambda q: Rational(W.tnew(k2, 2, q)), 't%d' % k2)]
            ok, txt = fit(T, cols); print('(%2d,%2d) a = b, genuine chars %s : %s %s' % (a, b, sorted(chars) or '-', 'EXACT' if ok else 'NO', txt[:300]), flush=True)
print('P1 tally: pass %d, fail %d' % (npass, nfail))
