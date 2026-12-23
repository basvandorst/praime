"""Theory-guided exact fits for G_12, G_14 (Weierstrass-weighted quintic family, # = q^4(q-1)), using the Faber-van der Geer structure:
terms  q^i (i = 1..-5),  S_12 (q+1) q^j and S_16 (q+1) q^j (j = -5..-2), for G_14 also S_18 (q+1) q^j; variant without the (q+1) factor.
Exact rational solve on the first len(cols) primes, validation on the rest (>= 3)."""
import re, sys
from sympy import Matrix, Rational
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from hecke_trace import basics, trace, dim_S
data = {}
for fn in ['genus2_fast.log', 'genus2_fast_big.log']:
    for line in open(fn):
        m = re.match(r'q=\s*(\d+) #=(\d+) G_m\(even m<=20\)=\[(.*?)\]', line)
        if m: data[int(m.group(1))] = (int(m.group(2)), [int(x) for x in m.group(3).split(',')])
ps = sorted(data); print('primes', ps, len(ps), flush=True)
N = 80; D_, E4, E6 = basics(N); TR = {}
def S(k, q):
    if (k, q) not in TR: TR[(k, q)] = int(trace(k, q, N, D_, E4, E6)) if dim_S(k) else 0
    return TR[(k, q)]
def fit(name, y, cols, minheld=3):
    if len(cols) > len(ps) - minheld: print(name, 'too many unknowns', len(cols)); return
    fitq = ps[:len(cols)]; testq = ps[len(cols):]
    A = Matrix([[f(q) for f, _ in cols] for q in fitq]); b = Matrix([y[q] for q in fitq])
    try: sol = A.solve(b)
    except Exception as e: print(name, 'singular'); return
    ok = all(sum(sol[i] * f(q) for i, (f, _) in enumerate(cols)) == y[q] for q in testq)
    print('%s: %s (held out %d)' % (name, 'EXACT' if ok else 'no', len(testq)), '  ' + ' + '.join('(%s) %s' % (sol[i], lab) for i, (f, lab) in enumerate(cols) if sol[i] != 0) if ok else '', flush=True)
for m_idx, m in [(5, 12), (6, 14)]:
    y = {q: Rational(data[q][1][m_idx], data[q][0]) for q in ps}
    poly = [(lambda q, i=i: Rational(q) ** i, 'q^%d' % i) for i in range(1, -6, -1)]
    for withq1 in (True, False):
        fac = (lambda q: q + 1) if withq1 else (lambda q: 1)
        mods = []
        for k in ([12, 16] if m == 12 else [12, 16, 18]):
            for j in range(-5, -1):
                mods.append((lambda q, k=k, j=j: Rational(S(k, q)) * fac(q) * Rational(q) ** j, 'S%d%s q^%d' % (k, '(q+1)' if withq1 else '', j)))
        fit('G_%d/# poly + modular%s' % (m, ' with (q+1)' if withq1 else ''), y, poly + mods)
    # smaller variants: only j in {-5,-4,-3} and poly down to q^-4
    poly2 = [(lambda q, i=i: Rational(q) ** i, 'q^%d' % i) for i in range(1, -5, -1)]
    mods2 = [(lambda q, k=k, j=j: Rational(S(k, q)) * (q + 1) * Rational(q) ** j, 'S%d(q+1) q^%d' % (k, j)) for k in ([12, 16] if m == 12 else [12, 16, 18]) for j in (-5, -4, -3)]
    fit('G_%d/# small variant' % m, y, poly2 + mods2)
    mods3 = [(lambda q, k=k, j=j: Rational(S(k, q)) * Rational(q) ** j, 'S%d q^%d' % (k, j)) for k in ([12, 16] if m == 12 else [12, 16, 18]) for j in (-5, -4, -3, -2)]
    fit('G_%d/# small variant no (q+1)' % m, y, poly2 + mods3)

print('--- refined: G_12 with tau q^j, j = -6..0, no S16 (theory: S[16] enters only for a+b >= 14)')
y = {q: Rational(data[q][1][5], data[q][0]) for q in ps}
for polyrange, jr in [((1, -5), range(-6, 1)), ((2, -5), range(-6, 0)), ((1, -6), range(-6, 0)), ((0, -5), range(-7, 1)), ((1, -4), range(-7, 2))]:
    poly = [(lambda q, i=i: Rational(q) ** i, 'q^%d' % i) for i in range(polyrange[0], polyrange[1] - 1, -1)]
    mods = [(lambda q, j=j: Rational(S(12, q)) * Rational(q) ** j, 'S12 q^%d' % j) for j in jr]
    fit('G_12/# poly[%d..%d] + S12 q^[%d..%d]' % (polyrange[0], polyrange[1], min(jr), max(jr)), y, poly + mods)
    mods2 = [(lambda q, j=j: Rational(S(12, q)) * (q + 1) * Rational(q) ** j, 'S12(q+1) q^%d' % j) for j in jr]
    fit('G_12/# poly[%d..%d] + S12(q+1) q^[%d..%d]' % (polyrange[0], polyrange[1], min(jr), max(jr)), y, poly + mods2)
