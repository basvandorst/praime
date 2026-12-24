import sys, math, numpy as np; from kern_p0 import build_p0
P0 = int(sys.argv[1]); u = float(sys.argv[2]); SMALL = [3, 5, 7, 11]; XS = [50, 100, 200, 400, 800, 1200, P0]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3].astype(float); P = Q[-1]; M = P ** u
print('P = %d u = %.2f: triple-kernel prediction T_X with K^(p0)(J) = K(J) - K(J/p0), a coprime to p0' % (P, u))
for p0 in SMALL:
    K = build_p0(4, p0); print('p0 = %d: K_same^(p0) at J = 0.5, 1, 2, 3, 5, 10, 20: %s' % (p0, ', '.join('%.3f' % K['Ks'](j)[0] for j in (0.5, 1, 2, 3, 5, 10, 20))))
    for c, sc in ((1, 1.0), (3, -1.0)):
        row = []
        for X in XS:
            Qr = Q[(Q != p0) & (Q <= X)]; D = np.outer(Qr, Qr) * p0; np.fill_diagonal(D, 0.0); mask = D > 0
            Jp = np.sqrt(D[mask] / M); same = (np.mod(D[mask], 4) == 1); wgt = D[mask] ** -0.5
            kern = np.where(same, K['Ks'](Jp), K['Km'](Jp) + sc * K['Ko'](Jp)); row.append('X=%d: %+.1f' % (X, -2 * (wgt * kern).sum()))
        print('   class %d: ' % c + ' | '.join(row), flush=True)
print('exact (cellvar_exact_P2000.log), X = 400 / 800 / 1200 / 2000: class 1: p0=3: -17.1/-32.4/-33.4/-37.1, 5: -16.2/-32.8/-36.8/-40.5, 7: -15.3/-30.8/-39.3/-43.6, 11: -14.0/-27.6/-37.3/-41.6; class 3: 3: -1.9/-23.0/-36.3/-52.3, 5: -2.6/-19.1/-36.9/-55.4, 7: -3.3/-18.2/-34.2/-54.5, 11: -4.3/-16.1/-29.0/-50.8')
