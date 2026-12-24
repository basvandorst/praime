# DeltaVar_{p0}(c) with the restriction extended to every prime of the conductor by inclusion-exclusion over the divisors d of p p':
#   K^{(p0; p, p')}(J) = sum_{d | p p'} mu(d) K^{(p0)}(J / d)      (a-restriction only for p0; for p, p' >= 5 the a-restriction is <= 1/25 of a small part, neglected)
# with K^{(p0)} the even kernels of kern_p0 and the direct odd kernels of kern_direct.  argv: P0:u ...
import sys, math, numpy as np; from kern_p0 import build_p0; from kern_direct import build_odd
def primes_upto(P0):
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    Q = np.nonzero(s)[0]; return Q[Q >= 3].astype(float)
exact = {(2999, 1.5): {3: (-37.9, -63.4), 5: (-44.5, -72.0), 7: (-44.1, -68.2), 11: (-39.8, -63.7)}, (1999, 1.6): {3: (-37.1, -52.3), 5: (-40.5, -55.4), 7: (-43.6, -54.5), 11: (-41.6, -50.8)}}
for arg in sys.argv[1:]:
    P0, u = arg.split(':'); u = float(u); Q = primes_upto(int(P0)); P = int(Q[-1]); M = P ** u
    print('P = %d, u = %.2f (restriction: p0 and, by inclusion-exclusion, both primes of every pair)' % (P, u))
    for p0 in (3, 5, 7, 11):
        KE = build_p0(4, p0); KO = build_odd((p0,)); Qr = Q[Q != p0]
        Pa = np.repeat(Qr, len(Qr)); Pb = np.tile(Qr, len(Qr)); m = Pa != Pb; Pa = Pa[m]; Pb = Pb[m]; Dm = p0 * Pa * Pb; J = np.sqrt(Dm / M); wgt = Dm ** -0.5; same = np.mod(Dm, 4) == 1
        def kk(f, J): return f(J)
        res = {}
        for nm, fe, fo in (('p0 only', None, None), ('all primes', None, None)):
            ke = np.where(same, KE['Ks'](J), KE['Km'](J)); ko = np.where(same, KO['Ko4'](J), KO['Ko'](J))
            if nm == 'all primes':
                for d in (Pa, Pb, Pa * Pb):
                    sg = -1.0 if d is not Pa * Pb and not (d is Pa and False) else 1.0
                sgn = [(-1.0, Pa), (-1.0, Pb), (1.0, Pa * Pb)]
                for sg, d in sgn:
                    Jd = J / d
                    ke = ke + sg * np.where(same, KE['Ks'](Jd), KE['Km'](Jd)); ko = ko + sg * np.where(same, KO['Ko4'](Jd), KO['Ko'](Jd))
            e = -2 * (wgt * ke).sum(); o = -2 * (wgt * ko).sum(); res[nm] = (e, o)
        ex = exact.get((P, u), {}).get(p0)
        print('   p0 = %2d: p0-only even %+.1f odd %+.1f -> class 1 %+.1f class 3 %+.1f | all-primes even %+.1f odd %+.1f -> class 1 %+.1f class 3 %+.1f%s' % (p0, res['p0 only'][0], res['p0 only'][1], res['p0 only'][0] + res['p0 only'][1], res['p0 only'][0] - res['p0 only'][1], res['all primes'][0], res['all primes'][1], res['all primes'][0] + res['all primes'][1], res['all primes'][0] - res['all primes'][1], ('   exact %+.1f / %+.1f (even %+.1f, odd %+.1f)' % (ex[0], ex[1], (ex[0] + ex[1]) / 2, (ex[0] - ex[1]) / 2)) if ex else ''), flush=True)
