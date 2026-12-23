"""G_12 with the level-2 ingredient: the unique level-2 Siegel cusp form of weight (4,7) with S_6-character s[5,1] (a+b = 12, (l,m) = (8,4)),
traces from the BFvdG database (L2_j4_k7.json, entry with character "5, 1"); plus tau(q) q^j and a Laurent polynomial.  Exact rational fit on the
first len(cols) primes, validation on the rest.  Several exponent windows."""
import re, sys, json
from sympy import Matrix, Rational
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from hecke_trace import basics, trace, dim_S
data = {}
for fn in ['genus2_fast.log', 'genus2_fast_big.log', 'genus2_fast_big2.log']:
    try:
        for line in open(fn):
            m = re.match(r'q=\s*(\d+) #=(\d+) G_m\(even m<=20\)=\[(.*?)\]', line)
            if m: data[int(m.group(1))] = (int(m.group(2)), [int(x) for x in m.group(3).split(',')])
    except FileNotFoundError: pass
EXCL = set(int(a) for a in sys.argv[1:]); ps = sorted(q for q in data if q not in EXCL); print('primes', ps, len(ps), flush=True)
N = 80; D_, E4, E6 = basics(N); TR = {}
def S(k, q):
    if (k, q) not in TR: TR[(k, q)] = int(trace(k, q, N, D_, E4, E6)) if dim_S(k) else 0
    return TR[(k, q)]
def siegel(fn, char):
    for e in json.load(open('/tmp/claude-1000/s/687288074341/scratchpad/dl_vdg/' + fn)):
        if e['character'].replace(' ', '') == char: return {int(t['q']): int(t['value']) for t in e['traces']}
    raise KeyError
lam47 = siegel('L2_j4_k7.json', '5,1')
print('lambda_(4,7)[5,1] at q=3,7,11:', lam47[3], lam47[7], lam47[11], flush=True)
def fit(name, y, cols, minheld=3):
    if len(cols) > len(ps) - minheld: print(name, 'too many unknowns', len(cols)); return False
    fitq = ps[:len(cols)]; testq = ps[len(cols):]
    A = Matrix([[f(q) for f, _ in cols] for q in fitq]); b = Matrix([y[q] for q in fitq])
    try: sol = A.solve(b)
    except Exception: print(name, 'singular'); return False
    ok = all(sum(sol[i] * f(q) for i, (f, _) in enumerate(cols)) == y[q] for q in testq)
    print('%s: %s (held out %d)' % (name, 'EXACT' if ok else 'no', len(testq)), ('  ' + ' + '.join('(%s) %s' % (sol[i], lab) for i, (f, lab) in enumerate(cols) if sol[i] != 0)) if ok else '', flush=True)
    return ok
y = {q: Rational(data[q][1][5], data[q][0]) for q in ps}
P = lambda hi, lo: [(lambda q, i=i: Rational(q) ** i, 'q^%d' % i) for i in range(hi, lo - 1, -1)]
T = lambda js: [(lambda q, j=j: Rational(S(12, q)) * Rational(q) ** j, 'tau q^%d' % j) for j in js]
T1 = lambda js: [(lambda q, j=j: Rational(S(12, q)) * (q + 1) * Rational(q) ** j, 'tau(q+1) q^%d' % j) for j in js]
L = lambda js: [(lambda q, j=j: Rational(lam47[q]) * Rational(q) ** j, 'lam47 q^%d' % j) for j in js]
for name, cols in [
    ('poly[1..-5] + tau q^[-4..0] + lam q^[-5..-2]', P(1, -5) + T(range(-4, 1)) + L(range(-5, -1))),
    ('poly[1..-4] + tau q^[-4..0] + lam q^[-6..-2]', P(1, -4) + T(range(-4, 1)) + L(range(-6, -1))),
    ('poly[1..-5] + tau(q+1) q^[-5..-2] + lam q^[-5..-2]', P(1, -5) + T1(range(-5, -1)) + L(range(-5, -1))),
    ('poly[1..-5] + tau q^[-5..-1] + lam q^[-6..-3]', P(1, -5) + T(range(-5, 0)) + L(range(-6, -2))),
    ('poly[2..-5] + tau q^[-4..-1] + lam q^[-5..-2]', P(2, -5) + T(range(-4, 0)) + L(range(-5, -1))),
    ('poly[1..-5] + tau(q+1) q^[-4..-2] + lam (q+1) q^[-6..-3]', P(1, -5) + T1(range(-4, -1)) + [(lambda q, j=j: Rational(lam47[q]) * (q + 1) * Rational(q) ** j, 'lam47(q+1) q^%d' % j) for j in range(-6, -2)]),
    ('poly[0..-5] + tau q^[-5..0] + lam q^[-6..-2]', P(0, -5) + T(range(-5, 1)) + L(range(-6, -1))),
]:
    fit('G_12/# ' + name, y, cols)

print('--- exponents from the weight count: s_12 = sum c_ab q^{6-(a+b)/2} sigma_ab; lambda_(4,7) only via V_{8,4} at L^0 => lam/q^3; tau via V_{9,3} (L^0 -> tau/q^3), V_{9,1} (-> tau/q^2), V_{11,1} (L^2 -> tau/q)')
for name, cols in [
    ('poly[1..-5] + tau/q, tau/q^2, tau/q^3 + lam/q^3', P(1, -5) + T([-1, -2, -3]) + L([-3])),
    ('poly[2..-6] + tau/q, tau/q^2, tau/q^3 + lam/q^3', P(2, -6) + T([-1, -2, -3]) + L([-3])),
    ('poly[1..-5] + tau q^[-4..0] + lam/q^3', P(1, -5) + T(range(-4, 1)) + L([-3])),
    ('poly[1..-5] + tau q^[-4..0] + lam/q^2', P(1, -5) + T(range(-4, 1)) + L([-2])),
    ('poly[1..-5] + tau q^[-4..0] + lam/q^4', P(1, -5) + T(range(-4, 1)) + L([-4])),
    ('poly[1..-5] + tau q^[-4..0] + lam/q^3 + lam/q^4', P(1, -5) + T(range(-4, 1)) + L([-3, -4])),
    ('poly[1..-5] + tau q^[-4..0] + lam/q^2 + lam/q^3', P(1, -5) + T(range(-4, 1)) + L([-2, -3])),
]:
    fit('G_12/# ' + name, y, cols)
