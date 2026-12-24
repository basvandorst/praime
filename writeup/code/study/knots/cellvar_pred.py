# Prediction of the variance modulation by a small prime p0:  DeltaVar_{p0}(class c) = Var(S_k | (p0/k) = +1) - Var(S_k | (p0/k) = -1)
#   = 2 sum_{p != p', both != p0} E_k[(p p' p0 / k) | k = c mod 4]  = -2 sum (p p' p0)^{-1/2} Kc(J'),  J' = sqrt(p p' p0 / M),
#   Kc = K_same if p p' p0 = 1 mod 4, else K_mix + s_c K_odd (s_1 = +1, s_3 = -1): the pair machinery of 9o with D -> D' = p p' p0.
# For p0 = 2 the character has conductor 8 p p' (not available: printed as n/a).  P0, u, p0-list from argv.  Window m = 4.
import sys, math, numpy as np; from kern_m import build
K = build(4); P0 = int(sys.argv[1]); u = float(sys.argv[2]); SMALL = [int(x) for x in sys.argv[3].split(',')]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3].astype(float); P = Q[-1]; M = P ** u
print('P = %d, u = %.2f, M = %.0f' % (P, u, M))
for p0 in SMALL:
    Qr = Q[Q != p0]; D = np.outer(Qr, Qr) * p0; np.fill_diagonal(D, 0.0); mask = D > 0
    Jp = np.sqrt(D[mask] / M); same = (np.mod(D[mask], 4) == 1)
    wgt = D[mask] ** -0.5
    ks = K['Ks'](Jp); km = K['Km'](Jp); ko = K['Ko'](Jp)
    out = []
    for c, sc in ((1, 1.0), (3, -1.0)):
        kern = np.where(same, ks, km + sc * ko); out.append(-2 * (wgt * kern).sum())
    print('p0 = %2d: predicted DeltaVar (class 1, class 3) = %+.2f, %+.2f   [same-type pairs %.1f%%]' % (p0, out[0], out[1], 100 * same.mean()), flush=True)
print('measured at P = 1999, u = 1.6 (cells_P2000_u16.log, in terms of (p0/k)): class 1: p0 = 3: -45.5, 5: -43.3, 7: -45.6, 11: -42.5 (k mod 8 / (2/k): -56.6); class 3: 3: -48.3, 5: -59.8, 7: -53.1, 11: -50.3 ((2/k): -72.9)')
