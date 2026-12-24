# Odd part of DeltaVar_{p0} by X-shells at P = 2999, u = 1.5, p0 = 3 (and 5): direct-kernel prediction per shell vs exact (cellvar_exact_P3000_u15.log).
import math, numpy as np; from kern_p0 import build_p0; from kern_direct import build_odd
def primes_upto(P0):
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    Q = np.nonzero(s)[0]; return Q[Q >= 3].astype(float)
Q = primes_upto(3000); P = Q[-1]; M = P ** 1.5; XS = [50, 100, 200, 400, 800, 1200, 3000]
exact = {3: {'c1': [-0.2, -1.0, -5.0, -17.8, -31.2, -32.5, -37.9], 'c3': [0.1, 0.4, 1.2, -3.1, -24.9, -36.5, -63.4]}, 5: {'c1': [-0.2, -0.9, -5.6, -17.0, -32.8, -35.1, -44.5], 'c3': [0.1, 0.4, 1.4, -3.5, -21.1, -37.6, -72.0]}}
for p0 in (3, 5):
    KE = build_p0(4, p0); KO = build_odd((p0,)); Qr = Q[Q != p0]
    print('p0 = %d: cumulative by X: even part pred / exact, odd part pred / exact' % p0)
    for i, X in enumerate(XS):
        Qx = Qr[Qr <= X]; D = np.outer(Qx, Qx) * p0; np.fill_diagonal(D, 0.0); m = D > 0; Dm = D[m]; J = np.sqrt(Dm / M); wgt = Dm ** -0.5
        same = np.mod(Dm, 4) == 1; ke = np.where(same, KE['Ks'](J), KE['Km'](J)); ko = np.where(same, KO['Ko4'](J), KO['Ko'](J))
        e = -2 * (wgt * ke).sum(); o = -2 * (wgt * ko).sum(); ee = (exact[p0]['c1'][i] + exact[p0]['c3'][i]) / 2; oe = (exact[p0]['c1'][i] - exact[p0]['c3'][i]) / 2
        print('   X = %4d (J\' up to %.1f): even %+.1f / %+.1f   odd %+.1f / %+.1f' % (X, math.sqrt(p0 * X * X / M), e, ee, o, oe), flush=True)
