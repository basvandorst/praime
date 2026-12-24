"""Is the sextic family q times the quintic family?  Fit (E6 - q E5)/(q(q-1)) on the level-2 sign-split traces and a polynomial."""
import sys, json, sympy as sp
sys.path.insert(0, '.')
import w1_theory as W
E5 = json.load(open('genus2_local_E.json')); E6 = json.load(open('sextic_local_E.json'))
qs = sorted(int(q) for q in E6['0,0'])
tr = W.pt['traces']
def col(name, q):
    if name == 'one': return 1
    k, rest = name.split('_'); return int(tr[k][rest][str(q)])
names = ['one'] + ['%d_%s' % (k, s) for k in (8, 10, 12, 14, 16, 18) for s in ('G2new_plus', 'G2new_minus') if W.dsign(k, 1 if s.endswith('plus') else -1) > 0]
for ab in sorted(E6, key=lambda t: (sum(map(int, t.split(','))), int(t.split(',')[1]))):
    a, b = map(int, ab.split(','))
    y = {q: sp.Rational(int(E6[ab][str(q)]) - q * int(E5[ab][str(q)]), q * (q - 1)) for q in qs}
    # basis: q^j (j <= 8) and name * q^j (j <= 2)
    cols = [(lambda q, j=j: sp.Integer(q)**j, 'q^%d' % j) for j in range(0, 9)]
    for nm in names[1:]:
        for j in range(0, 3): cols.append((lambda q, nm=nm, j=j: col(nm, q) * sp.Integer(q)**j, '%s q^%d' % (nm, j)))
    n = len(cols)
    if n > len(qs):   # too many unknowns: restrict to forms of weight <= a + 3
        cols = [c for c in cols if c[1].startswith('q^') or int(c[1].split('_')[0]) <= a + 3]
        n = len(cols)
    if n > len(qs): print(ab, 'skip (unknowns %d > primes %d)' % (n, len(qs))); continue
    A = sp.Matrix([[c(q) for c, _ in cols] for q in qs[:n]]); bv = sp.Matrix([y[q] for q in qs[:n]])
    try: sol = A.LUsolve(bv)
    except Exception as e: print(ab, 'singular'); continue
    ok = all(sum(sol[i] * c(q) for i, (c, _) in enumerate(cols)) == y[q] for q in qs[n:])
    print(ab, 'EXACT (%d held out)' % (len(qs) - n) if ok else 'NO', ':', ' + '.join('(%s) %s' % (sol[i], lab) for i, (c, lab) in enumerate(cols) if sol[i] != 0)[:200], flush=True)
