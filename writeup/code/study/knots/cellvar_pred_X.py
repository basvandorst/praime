import sys, math, numpy as np; from kern_m import build
K = build(4); P0 = int(sys.argv[1]); u = float(sys.argv[2]); SMALL = [3, 5, 7, 11]; XS = [50, 100, 200, 400, 800, 1200, P0]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3].astype(float); P = Q[-1]; M = P ** u
print('kernel prediction T_X = -2 sum over pairs p != pp <= X of (p pp p0)^(-1/2) Kc(J)')
for c, sc in ((1, 1.0), (3, -1.0)):
    for p0 in SMALL:
        row = []
        for X in XS:
            Qr = Q[(Q != p0) & (Q <= X)]; D = np.outer(Qr, Qr) * p0; np.fill_diagonal(D, 0.0); mask = D > 0
            Jp = np.sqrt(D[mask] / M); same = (np.mod(D[mask], 4) == 1); wgt = D[mask] ** -0.5
            kern = np.where(same, K['Ks'](Jp), K['Km'](Jp) + sc * K['Ko'](Jp)); row.append('X=%d: %+.1f' % (X, -2 * (wgt * kern).sum()))
        print('class %d, p0 = %2d: ' % (c, p0) + ' | '.join(row), flush=True)
