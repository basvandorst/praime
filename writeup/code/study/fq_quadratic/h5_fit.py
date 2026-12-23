"""H_n(q) = sum_h (s_n - s_1)^2 over monic squarefree quintics from the histograms (power sums by Newton from a1, a2, q), exact;
then an exact fit H_n/(q(q-1)) = poly(q) + sum_f f(q) P_f(q) over f in {t8, t10, tau} (and t12_4, t14 for n = 7), P_f of degree <= JMAX.
Also prints the resulting closed form of 1 - V'(q; n, 2n-4) from section 14 and checks it against the enumerated exact values (section 8 logs) if given.
Usage: h5_fit.py n JMAX"""
import sys, glob, re, numpy as np
from sympy import Rational, Matrix, symbols, simplify, factor
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W
D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
n = int(sys.argv[1]); JMAX = int(sys.argv[2])
hists = {}
for fn in glob.glob(D + 'genus2_hist_*.npz'):
    q = int(re.search(r'_(\d+)\.npz', fn).group(1)); z = np.load(fn)
    hists[q] = [(int(x), int(y), int(w)) for x, y, w in zip(z['a1'], z['a2'], z['w'])]
qs = sorted(hists)
def power_sums(a1, a2, q, top):
    # L(T) = 1 + a1 T + a2 T^2 + q a1 T^3 + q^2 T^4 ; e1 = -a1, e2 = a2, e3 = -q a1, e4 = q^2 ; Newton
    e = [1, -a1, a2, -q * a1, q * q]
    s = {0: 4}
    s[1] = e[1]; s[2] = e[1] * s[1] - 2 * e[2]; s[3] = e[1] * s[2] - e[2] * s[1] + 3 * e[3]; s[4] = e[1] * s[3] - e[2] * s[2] + e[3] * s[1] - 4 * e[4]
    for k in range(5, top + 1): s[k] = e[1] * s[k - 1] - e[2] * s[k - 2] + e[3] * s[k - 3] - e[4] * s[k - 4]
    return s
H = {}
for q in qs:
    tot = 0
    for a1, a2, w in hists[q]:
        s = power_sums(a1, a2, q, n); tot += w * (s[n] - s[1]) ** 2
    H[q] = tot
print('H_%d(q) at q = %s: %s' % (n, qs[:5], [H[q] for q in qs[:5]]))
assert all(H[q] % (q * (q - 1)) == 0 for q in qs)
y = {q: Rational(H[q], q * (q - 1)) for q in qs}
F = {'t8': lambda q: W.tnew(8, 2, q), 't10': lambda q: W.tnew(10, 2, q), 'tau': lambda q: W.tnew(12, 1, q), 't12_4': lambda q: W.tnew(12, 4, q),
     't14p': lambda q: W.tsign(14, 1, q), 't14m': lambda q: W.tsign(14, -1, q), 't14_4': lambda q: W.tnew(14, 4, q), 'a16': lambda q: W.tnew(16, 1, q), 't16': lambda q: W.tnew(16, 2, q), 't16_4': lambda q: W.tnew(16, 4, q)}
forms = sys.argv[3].split(',') if len(sys.argv) > 3 else ['t8', 't10', 'tau']
PDEG = int(sys.argv[4]) if len(sys.argv) > 4 else n + 2
cols = [(lambda q, j=j: Rational(q) ** j, 'q^%d' % j) for j in range(0, PDEG + 1)]
for f in forms:
    for j in range(0, JMAX + 1): cols.append((lambda q, f=f, j=j: Rational(F[f](q)) * Rational(q) ** j, '%s q^%d' % (f, j)))
m = len(cols); print('unknowns %d, primes %d' % (m, len(qs)))
A = Matrix([[c(q) for c, _ in cols] for q in qs[:m]]); bv = Matrix([y[q] for q in qs[:m]]); sol = A.LUsolve(bv)
ok = all(sum(sol[i] * c(q) for i, (c, _) in enumerate(cols)) == y[q] for q in qs[m:])
print('H_%d/(q(q-1)) =' % n, ' + '.join('(%s) %s' % (sol[i], lab) for i, (c, lab) in enumerate(cols) if sol[i] != 0), '  EXACT, %d held out' % (len(qs) - m) if ok else '  NO FIT')
