"""Round 203, independent check of the form used in r203.py (no Legendre matrices from r203 in parts A, B).

A. Each place by direct mpmath quadrature of its definition, for f1 = (a^2 - x^2)^2 (even) and
   f2 = x (a^2 - x^2)^2 (odd) at X = 3 and 6, against the Legendre matrices of r203.py (polynomial test
   functions are represented exactly for N >= 6).
B. Total against the zero side: Q(f) = sum over zeros |fhat(gamma)|^2 (40,000 zeros of the repo file, all on
   the line; fhat in closed form by Bessel functions), plus a tail bound.
C. lambda_even, lambda_odd at X = 3, 4, 6 against the Fourier-basis code bootstrap/weil.py (both are upper bounds).
"""
import sys, os, json
from mpmath import mp, mpf, quad, exp, log, sqrt, pi, digamma, besselj, gamma, matrix, eigsy
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, 'bootstrap'))
mp.dps = 30
ok = True
def check(name, cond, info=''):
    global ok
    ok = ok and bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name, info)

zeros = [mpf(l.split()[0]) for l in open(os.path.join(here, '../../data/riemann/zeros_40000_flint.txt')) if l.strip()]
check('40000 zeros read', len(zeros) == 40000 and abs(zeros[0] - mpf('14.134725141734695')) < 1e-12)

def places_direct(f, a, X):
    L = 2 * a
    g = lambda w: quad(lambda x: f(x) * f(x - w), [w - a, a]) if w < L else mpf(0)
    g0 = g(mpf(0))
    k = lambda u: exp(-u / 2) / (1 - exp(-2 * u))
    tail = quad(k, [L, 2 * L, mp.inf])
    arch = (digamma(mpf(1) / 4) - log(pi)) * g0 - quad(lambda u: k(u) * (2 * g(u) - 2 * g0), [0, L / 2, L]) + 2 * tail * g0
    al = quad(lambda x: f(x) * exp(x / 2), [-a, a]); be = quad(lambda x: f(x) * exp(-x / 2), [-a, a])
    out = {'arch': arch / g0, 'pole': 2 * al * be / g0}
    from sympy import factorint
    for n in range(2, int(X) + 1):
        fac = factorint(n)
        if len(fac) == 1 and log(n) < L - mpf(10) ** -20:
            p = list(fac)[0]
            out['%d^%d' % (p, fac[p])] = -log(p) / sqrt(n) * 2 * g(log(mpf(n))) / g0
    return out, g0

def zero_side(nu, odd, a):
    # even: fhat(t) = sqrt(pi) Gamma(nu+1) (2a/t)^(nu+1/2) J_(nu+1/2)(a t) for (a^2-x^2)^nu;
    # odd: x (a^2-x^2)^2 = -(1/6) d/dx (a^2-x^2)^3, so |fhat(t)| = (t/6) |transform of (a^2-x^2)^3|
    import numpy as np
    from scipy.special import jv
    t = np.array([float(z) for z in zeros]); af = float(a)
    m = nu + 1 if odd else nu
    F = np.sqrt(np.pi) * float(gamma(m + 1)) * (2 * af / t) ** (m + 0.5) * jv(m + 0.5, af * t)
    if odd:
        F = F * t / 6
    s = 2 * float(np.sum(F ** 2))                      # zeros +gamma and -gamma
    # tail: |J| <= sqrt(2/(pi z)), density of zeros <= ln(t)/(2 pi) per unit t
    T = t[-1]; C = np.pi * float(gamma(m + 1)) ** 2 * (2 * af) ** (2 * m + 1) * 2 / (np.pi * af)
    pw = 2 * m + 2 - (2 if odd else 0)
    tailb = 2 * C / (36 if odd else 1) * np.log(T) / (2 * np.pi) * 2 * T ** (1 - pw) / (pw - 1)
    return s, tailb

from r203 import Form, analyse, to_mp, sector_idx, arb, ctx
from sympy import primerange
for X in (3, 6):
    a = log(mpf(X)) / 2
    for name, f, par, nu in (('f1', lambda x: (a * a - x * x) ** 2, 0, 2), ('f2', lambda x: x * (a * a - x * x) ** 2, 1, 2)):
        direct, g0 = places_direct(f, a, X)
        # Legendre side: coefficients of f in the orthonormal basis by quadrature
        N = 8; ctx.prec = 200; mp.prec = 200
        res, F, pieces, tot = analyse(arb(X).log(), N, 200, places=False)
        idx = list(range(N))
        from mpmath import legendre
        aa = log(mpf(X)) / 2
        coef = matrix([quad(lambda x: f(x) * sqrt(mpf(2 * j + 1) / (2 * aa)) * legendre(j, x / aa), [-aa, 0, aa]) for j in idx])
        nrm = (coef.T * coef)[0, 0]
        mp.dps = 30
        check('X=%d %s norm' % (X, name), abs(nrm / g0 - 1) < mpf(10) ** -20)
        tot_d = mpf(0); worst = mpf(0)
        for key, M in pieces.items():
            val = (coef.T * to_mp(M, idx) * coef)[0, 0] / nrm
            worst = max(worst, abs(val - direct[key])); tot_d += direct[key]
        check('X=%d %s places: Legendre matrix = direct quadrature (%d places)' % (X, name, len(pieces)), worst < mpf(10) ** -20 and len(pieces) == len(direct), 'max diff %s' % mp.nstr(worst, 3))
        zs, tb = zero_side(nu, par == 1, a)
        zs /= float(g0); tb /= float(g0)
        check('X=%d %s total = zero side' % (X, name), abs(float(tot_d) - zs) < 1e-8 + tb, 'places %.12f zeros %.12f tail <= %.1e; ' % (float(tot_d), zs, tb) + ' '.join('%s %.6f' % (k, float(v)) for k, v in direct.items()))

import weil
ref = json.load(open(os.path.join(here, '../../data/study/r203.json')))
for X, Nf in ((3, 24), (4, 24), (6, 24)):
    mp.dps = 60
    a = log(mpf(X)) / 2
    H = weil.build_A(a, Nf) - weil.comb(a, Nf, list(primerange(2, X + 1)))
    E, O = weil.sectors(a, Nf, H)
    fe = min(eigsy(E, eigvals_only=True)); fo = min(eigsy(O, eigvals_only=True))
    le = mpf(ref['lambda'][str(X)]['even']); lo = mpf(ref['lambda'][str(X)]['odd'])
    check('X=%d Fourier (49 fns) vs Legendre lowest eigenvalues within a factor 2' % X, mpf(1) / 2 < fe / le < 2 and mpf(1) / 2 < fo / lo < 2,
          'even %s / %s, odd %s / %s' % (mp.nstr(fe, 5), mp.nstr(le, 5), mp.nstr(fo, 5), mp.nstr(lo, 5)))
print('ALL PASS' if ok else 'SOME FAILED')
sys.exit(0 if ok else 1)
