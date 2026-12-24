# Predicted even/odd parts of DeltaVar_p0 cumulative by X for window m, P0, u (compare with cellvar_exact_m output).
import sys, math, numpy as np; from kern_p0 import build_p0; from kern_direct_m import make
P0 = int(sys.argv[1]); u = float(sys.argv[2]); MEXP = int(sys.argv[3]); XS = [200, 400, 800, 1200, P0]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3].astype(float); P = Q[-1]; M = P ** u; build_odd = make(MEXP)[0]
for p0 in (3, 5):
    KE = build_p0(MEXP, p0); KO = build_odd((p0,)); Qr = Q[Q != p0]; line = 'm = %d p0 = %d: ' % (MEXP, p0)
    for X in XS:
        Qx = Qr[Qr <= X]; D = np.outer(Qx, Qx) * p0; np.fill_diagonal(D, 0.0); Dm = D[D > 0]; J = np.sqrt(Dm / M); wgt = Dm ** -0.5; same = np.mod(Dm, 4) == 1
        ke = np.where(same, KE['Ks'](J), KE['Km'](J)); ko = np.where(same, KO['Ko4'](J), KO['Ko'](J))
        line += 'X=%d (J\'<=%.1f): even %+.1f odd %+.1f | ' % (X, J.max(), -2 * (wgt * ke).sum(), -2 * (wgt * ko).sum())
    print(line, flush=True)
