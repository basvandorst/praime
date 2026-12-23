"""Laurent fit of g_m(q) = G_m / (q^4 (q-1)) with powers q^1 .. q^-4 plus optional tau(q) q^-j; exact rationals; 7 primes, report held-out."""
import re, sys
from sympy import Matrix, Rational
sys.path.insert(0, '.')
from am_sums import forms
data = {}
for fn in ['genus2_family.log', 'genus2_q23.log']:
    try:
        for line in open(fn):
            m = re.match(r'q=\s*(\d+) #sqfree quintics=(\d+)\s+G_m .*: \[(.*)\]', line)
            if m: data[int(m.group(1))] = [int(x) for x in m.group(3).split(',')]
    except FileNotFoundError: pass
ps = sorted(data); F = forms(40); tau = F[12]
print('primes', ps)
for m in range(2, 21, 2):
    g = {q: Rational(data[q][m-1], q**4 * (q-1)) for q in ps}
    best = None
    for lo in (-1, -2, -3, -4):
      for hi in (1, 2, 3):
        for tj in [None] + [(a,) for a in range(1, 6)] + [(a, b) for a in range(1, 6) for b in range(a + 1, 6)]:
            cols = [lambda q, j=j: Rational(q)**j for j in range(hi, lo - 1, -1)]
            if tj is not None:
                for t in tj: cols.append(lambda q, t=t: Rational(tau[q], q**t))
            if len(cols) >= len(ps): continue
            fitq = ps[:len(cols)]; testq = ps[len(cols):]
            A = Matrix([[c(q) for c in cols] for q in fitq]); b = Matrix([g[q] for q in fitq])
            try: sol = A.solve(b)
            except Exception: continue
            res = [sum(sol[i] * c(q) for i, c in enumerate(cols)) - g[q] for q in testq]
            if all(r == 0 for r in res):
                best = (lo, tj, [str(x) for x in sol], len(testq), hi); break
        if best: break
      if best: break
    if best: print('m=%2d: EXACT with powers q^%d..q^%d%s, %d held out, coefficients (high power first, then tau terms) = %s' % (m, best[4], best[0], '' if best[1] is None else ' + tau/q^' + str(best[1]), best[3], best[2]))
    else: print('m=%2d: no exact Laurent(+tau) fit with <= %d terms' % (m, len(ps)-1))
