# Exact dual expansion for SAME-CLASS pairs (p, p' = 1 mod 4, D = pp' = 1 mod 4): chi_D = (./D) even primitive mod D; over odd squarefree k:
#   sum_k chi_D(k) Phi(k/M) = sum_{(a,2D)=1} mu(a) (X_a/sqrt D) sum_{l>=1} chi_D(l) [Phihat(l X_a/D) - (1/2) chi_D(2) Phihat(l X_a/(2D))]
#   -> sqrt(D) E_k[(D/k)] = sum_l chi_D(l) c_l + chi_D(2) sum_l chi_D(l) c'_l,  c_l = (pi^2/(2 F0)) sum_a mu/a^2 Phihat(l/(a^2 J^2)),  c'_l = -(1/2)(pi^2/(2 F0)) sum_a mu/a^2 Phihat(l/(2 a^2 J^2)).
# Check per pair against the exact enumeration; squares part vs -K_same (9m: dual squares -2K, 2j^2 refund +K).
import sys, math, numpy as np; from kern_m import build; from sympy import primerange, mobius
K = build(4); HE4 = lambda z: z**4 - 6 * z**2 + 3
ph = lambda eta: math.sqrt(2 * math.pi) * np.exp(-(2 * math.pi * np.asarray(eta, float)) ** 2 / 2) * HE4(2 * math.pi * np.asarray(eta, float)); PH0 = float(ph(0.0))
MU = [(a, int(mobius(a))) for a in range(1, 402, 2) if mobius(a) != 0]
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
P1 = [p for p in primerange(400, 800) if p % 4 == 1]; TAB = {p: leg_tab(p) for p in P1}
pairs = [(p, q) for i, p in enumerate(P1) for q in P1[i + 1:]]
for J in (1.0, 1.5, 2.0, 3.0):
    LM = int(6 * J * J * 900) + 2; L = np.arange(1, LM + 1); c = np.zeros(LM); c2 = np.zeros(LM)
    for a, mu in MU:
        e = L / (a * a * J * J); c += mu / a**2 * np.where(e < 3, ph(np.minimum(e, 3)), 0.0); c2 += mu / a**2 * np.where(e / 2 < 3, ph(np.minimum(e / 2, 3)), 0.0)
    c *= math.pi**2 / (2 * PH0); c2 *= -0.5 * math.pi**2 / (2 * PH0)
    issq = np.array([math.isqrt(int(l))**2 == l for l in L]); ks = K['Ks'](J)[0]
    print('J = %.1f: squares part: sum_sq c = %+.4f, sum_sq c2 = %+.4f (times chi_D(2) = +-1), K_same = %+.4f  [9m: -2K + K refund: expect sum_sq c = -2K... see output]' % (J, c[issq].sum(), c2[issq].sum(), ks))
    ex = []; tot = []; nsq = []
    for p, q in pairs:
        D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
        for dd in range(3, math.isqrt(KM) + 1, 2): sq[(dd * dd - 1) // 2::dd * dd] = False
        k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
        chi = TAB[p][k % p].astype(float) * TAB[q][k % q].astype(float)        # (D/k) = (k/p)(k/q) for p, q = 1 mod 4
        ex.append((w * chi).sum() / w.sum() * math.sqrt(D))
        chiL = TAB[p][L % p].astype(float) * TAB[q][L % q].astype(float); chi2 = chiL[1]
        tot.append((chiL * (c + chi2 * c2)).sum()); nsq.append((chiL * (c + chi2 * c2))[~issq].sum())
    ex = np.array(ex); tot = np.array(tot); nsq = np.array(nsq)
    print('   n = %d: exact vs model total: corr %.4f, mean diff %+.4f, sd diff %.4f | exact mean %+.4f (pred -K_same %+.4f) | exact remainder sd %.3f, model non-square sd %.3f, corr %.4f' % (len(pairs), np.corrcoef(ex, tot)[0, 1], (ex - tot).mean(), (ex - tot).std(), ex.mean(), -ks, (ex + ks).std(), nsq.std(), np.corrcoef(ex + ks, nsq)[0, 1]), flush=True)
