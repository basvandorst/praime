# Which dual frequencies carry the per-pair spread?  For band [400, 800), m = 4, J = 1.5 and 2: compute per pair the exact pooled remainder and the
# model terms T_l = chi_D(l) d_l (multiplicative bookkeeping of nonsq_sd_mult.py, a-sum included), then regress: Var(R), sum_l Var(T_l), Var(sum_l T_l), Cov(R, sum_l T_l).
import sys, math, numpy as np; from kern_m import build; from sympy import primerange, mobius
K = build(4); HE4 = lambda z: z**4 - 6 * z**2 + 3
ph = lambda eta: math.sqrt(2 * math.pi) * np.exp(-(2 * math.pi * np.asarray(eta, float)) ** 2 / 2) * HE4(2 * math.pi * np.asarray(eta, float)); PH0 = float(ph(0.0))
MU = [(a, int(mobius(a))) for a in range(1, 402, 2) if mobius(a) != 0]
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
P1 = [p for p in primerange(400, 800) if p % 4 == 1]; P3 = [p for p in primerange(400, 800) if p % 4 == 3]; TAB = {p: leg_tab(p) for p in P1 + P3}
pairs = [(p, q) for p in P1 for q in P3]
for J in (1.5, 2.0):
    LM = int(3 * J * J * 900) + 2; L = np.arange(1, LM + 1); d = np.zeros(LM); ev = (L % 2 == 0)
    for a, mu in MU:
        e = L / (a * a * J * J); d += mu / a**2 * (np.where(e < 3, ph(np.minimum(e, 3)), 0.0) - 0.5 * ev * np.where(e / 4 < 3, ph(np.minimum(e / 4, 3)), 0.0))
    d *= math.pi**2 / (2 * PH0)
    issq = np.array([math.isqrt(int(l))**2 == l for l in L]); d[issq] = 0.0   # squares are the kernel
    km = K['Km'](J)[0]; R = []; T = []
    for p, q in pairs:
        D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
        for dd in range(3, math.isqrt(KM) + 1, 2): sq[(dd * dd - 1) // 2::dd * dd] = False
        k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
        chi = TAB[p][k % p].astype(float) * TAB[q][k % q].astype(float) * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
        R.append((w * chi).sum() / w.sum() * math.sqrt(D) + km)
        chiL = TAB[p][L % p].astype(float) * TAB[q][L % q].astype(float)      # chi_D(l) = (l/p)(l/q) (Jacobi, D = pq)
        T.append(chiL * d)
    R = np.array(R); T = np.array(T); S = T.sum(axis=1)
    print('J = %.1f: n = %d; exact pooled remainder: mean %+.4f sd %.3f | model sum_l chi(l) d_l: mean %+.4f sd %.3f | corr(R, model) = %.3f | residual sd %.3f' % (J, len(pairs), R.mean(), R.std(), S.mean(), S.std(), np.corrcoef(R, S)[0, 1], (R - S).std()))
    # variance budget by l-range of the model, and the top frequencies by sd
    for lo, hi in ((1, 4), (4, 10), (10, 30), (30, 100), (100, LM)):
        m = (L >= lo) & (L < hi); print('   model l in [%d, %d): sd of partial sum %.3f' % (lo, hi, T[:, m].sum(axis=1).std()))
    top = np.argsort(-T.std(axis=0))[:8]; print('   top single frequencies by sd: ' + ', '.join('l=%d (%.3f)' % (L[i], T[:, i].std()) for i in top), flush=True)
