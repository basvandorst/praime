# Combined out-of-sample prediction at a new window (m = 6), new u, new P: per-class variances (all odd primes) and the modulations DeltaVar_p0 for p0 = 3, 5.
import sys, math, numpy as np; from kern_m import build; from kern_p0 import build_p0; from kern_direct_m import make
P0 = int(sys.argv[1]); u = float(sys.argv[2]); MEXP = 6
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3].astype(float); P = Q[-1]; M = P ** u
K = build(MEXP); build_odd, kodd, F0, G0 = make(MEXP); KO = build_odd(())
print('m = 6 odd kernel check: direct kodd(1) = %.4f vs kern_m Ko(1) = %.4f; kodd(2) = %.4f vs %.4f' % (kodd(1.0), K['Ko'](1.0)[0], kodd(2.0), K['Ko'](2.0)[0]))
sa = (1 - 1 / (Q + 1)).sum()
D = np.outer(Q, Q); np.fill_diagonal(D, 0.0); Dm = D[D > 0]; J = np.sqrt(Dm / M); wgt = Dm ** -0.5; same = np.mod(Dm, 4) == 1
ke = np.where(same, K['Ks'](J), K['Km'](J)); ko = np.where(same, KO['Ko4'](J), KO['Ko'](J))
print('P = %d, u = %.2f, m = %d: predicted Var(S | class 1) = %.2f, Var(S | class 3) = %.2f  (sum a_p = %.2f)' % (P, u, MEXP, sa - (wgt * (ke + ko)).sum(), sa - (wgt * (ke - ko)).sum(), sa))
for p0 in (3, 5):
    KE = build_p0(MEXP, p0); KOp = build_odd((p0,)); Qr = Q[Q != p0]; D = np.outer(Qr, Qr) * p0; np.fill_diagonal(D, 0.0); Dm = D[D > 0]; J = np.sqrt(Dm / M); wgt = Dm ** -0.5; same = np.mod(Dm, 4) == 1
    ke = np.where(same, KE['Ks'](J), KE['Km'](J)); ko = np.where(same, KOp['Ko4'](J), KOp['Ko'](J)); e = -2 * (wgt * ke).sum(); o = -2 * (wgt * ko).sum()
    print('   predicted DeltaVar_%d: class 1 %+.1f, class 3 %+.1f (even %+.1f, odd %+.1f)' % (p0, e + o, e - o, e, o), flush=True)
