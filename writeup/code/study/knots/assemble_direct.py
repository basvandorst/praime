# DeltaVar_{p0}(c) with even kernels from kern_p0 (passed) and odd kernels from kern_direct (restricted dual-square sums), vs exact; plus a prediction at a fresh (P, u).
import sys, math, numpy as np; from kern_p0 import build_p0; from kern_direct import build_odd
def primes_upto(P0):
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    Q = np.nonzero(s)[0]; return Q[Q >= 3].astype(float)
ex = {3: (-37.1, -52.3), 5: (-40.5, -55.4), 7: (-43.6, -54.5), 11: (-41.6, -50.8)}
for arg in sys.argv[1:]:
    P0, u = arg.split(':'); u = float(u); Q = primes_upto(int(P0)); P = Q[-1]; M = P ** u
    print('P = %d, u = %.2f' % (P, u))
    for p0 in (3, 5, 7, 11):
        KE = build_p0(4, p0); KO = build_odd((p0,))
        Qr = Q[Q != p0]; D = np.outer(Qr, Qr) * p0; np.fill_diagonal(D, 0.0); mask = D > 0; Dm = D[mask]; J = np.sqrt(Dm / M); wgt = Dm ** -0.5
        same = (np.mod(Dm, 4) == 1); ke = np.where(same, KE['Ks'](J), KE['Km'](J)); ko = np.where(same, KO['Ko4'](J), KO['Ko'](J))
        e_part = -2 * (wgt * ke).sum(); o_part = -2 * (wgt * ko).sum()
        print('   p0 = %2d: DeltaVar class 1 = %+.1f, class 3 = %+.1f  (even %+.1f, odd %+.1f)%s' % (p0, e_part + o_part, e_part - o_part, e_part, o_part, '   exact %+.1f / %+.1f' % ex[p0] if int(P0) == 2000 and abs(u - 1.6) < 1e-9 else ''), flush=True)
