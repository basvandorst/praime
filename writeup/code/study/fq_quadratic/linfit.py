"""Linear exact fit of the theory remainder (+ Siegel s[5,1] trace added back, coefficient fixed at -1):
 T + Sieg = poly(q^0..q^{b+3}) + sum_{f in FORMS} f(q) * P_f(q),  P_f of degree <= JMAX.  Solve on the first n primes, check the rest.
 Usage: linfit.py a,b FORMS JMAX   e.g. linfit.py 10,2 t8,t10,tau 2"""
import sys
from sympy import Rational, Matrix
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W
from rule2_test import sieg
qs = W.qs
key = sys.argv[1]; a, b = map(int, key.split(',')); forms = sys.argv[2].split(','); JMAX = int(sys.argv[3])
F = {'t12': lambda q: W.tnew(12, 2, q), 't20': lambda q: W.tnew(20, 2, q), 'a20': lambda q: W.tnew(20, 1, q), 't8': lambda q: W.tnew(8, 2, q), 't10': lambda q: W.tnew(10, 2, q), 'tau': lambda q: W.tnew(12, 1, q), 't12_4': lambda q: W.tnew(12, 4, q),
     't14p': lambda q: W.tsign(14, 1, q), 't14m': lambda q: W.tsign(14, -1, q), 't14_4': lambda q: W.tnew(14, 4, q), 'a16': lambda q: W.tnew(16, 1, q),
     't16': lambda q: W.tnew(16, 2, q), 't16_4': lambda q: W.tnew(16, 4, q), 't10_4': lambda q: W.tnew(10, 4, q), 't6_4': lambda q: W.tnew(6, 4, q), 'a18': lambda q: W.tnew(18, 1, q), 't18': lambda q: W.tnew(18, 2, q)}
m = W.branching(a, b)
y = {}
for q in qs:
    T = Rational(int(W.Es[key][str(q)]), q * (q - 1)) + W.product_locus(a, b, q, m) - W.eis(a, b, q) - W.endo(a, b, q) - W.lifts(a, b, q)
    y[q] = T + sieg.get((a - b, b + 3), {}).get(q, 0)
    if __import__('os').environ.get('RULE'):
        from rule_test import endo_motive
        if __import__('os').environ.get('ENDO') == 'plain':
            k_, kp_ = a + b + 4, a - b + 2
            em = W.dnew(k_, 1) * W.tnew(kp_, 2, q) + (2 * W.dnew(k_, 1) + W.dnew(k_, 2)) * W.tnew(kp_, 1, q)
            split = endo_motive(a, b, q) - em
            y[q] -= (q**(b + 1) - q) * (em + (1 - W.dnew(k_, 1)) * split)   # plain part with L; sign-split part with L when S_k(1) = 0, with L^{b+1} when S_k(1) != 0
        else:
            y[q] -= (q**(b + 1) - q) * endo_motive(a, b, q)
    if __import__('os').environ.get('TWIST'):
        # twisted dictionary (24 Dec, product locus with Tate twist): the whole Conj. 8.1 bracket enters with -(2L^{b+1} - L) instead of -L^{b+1},
        # and Gamma_0(2) newforms of weight w = a+b-2r >= 8 enter with sum_{e=1}^{min(b, r, a+2-w)} (L^e - 1)
        from rule_test import endo_motive
        y[q] += (q**(b + 1) - q) * endo_motive(a, b, q)
        for r in range(1, 4):
            w = a + b - 2 * r
            if w < 8: continue
            emax = min(b, r, a + 2 - w)
            if emax <= 0: continue
            y[q] -= sum(q**e - 1 for e in range(1, emax + 1)) * W.tnew(w, 2, q)
    if __import__('os').environ.get('RULE3'):
        # weight a+b-2r level-2 newforms (r >= 1), present iff a+b-2r <= a+1, with sum_{e=1}^{min(b, r, (a-b)//2)} (1 - q^e)
        for r in range(1, 4):
            w = a + b - 2 * r
            if w < 8: continue
            emax = min(b, r, a + 2 - w)      # rule 3': read off from the 20 closed cases (a+b <= 14)
            if emax <= 0: continue
            y[q] -= sum(1 - q**e for e in range(1, emax + 1)) * W.tnew(w, 2, q)
cols = [(lambda q, j=j: Rational(q) ** j, 'q^%d' % j) for j in range(0, b + 4)]
for f in forms:
    f, jm = (f.split(':')[0], int(f.split(':')[1])) if ':' in f else (f, JMAX)
    for j in range(0, jm + 1):
        cols.append((lambda q, f=f, j=j: Rational(F[f](q)) * Rational(q) ** j, '%s q^%d' % (f, j)))
n = len(cols); print('unknowns %d, primes %d' % (n, len(qs)))
A = Matrix([[c(q) for c, _ in cols] for q in qs[:n]]); bv = Matrix([y[q] for q in qs[:n]])
sol = A.LUsolve(bv)
ok = all(sum(sol[i] * c(q) for i, (c, _) in enumerate(cols)) == y[q] for q in qs[n:])
print(key, 'EXACT (%d held out)' % (len(qs) - n) if ok else 'NO', ':', ' + '.join('(%s) %s' % (sol[i], lab) for i, (c, lab) in enumerate(cols) if sol[i] != 0))
