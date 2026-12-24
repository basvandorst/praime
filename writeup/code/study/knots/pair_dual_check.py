# Exact dual expansion for MIXED pairs (D = pq, p = 1, q = 3 mod 4, D = 3 mod 4): over odd k, (D/k) is the even Kronecker character psi = (D/.) of conductor 4D.
# Poisson (even real primitive psi mod 4D):  sum_{k sqfree} psi(k) Phi(k/M) = sum_{(a,2D)=1} mu(a) (X_a/sqrt(4D)) sum_{l>=1} psi(l) Phihat(l X_a/(4D)),  X_a = M/a^2.
# Hence sqrt(D) E_k[(D/k)] = sum_l psi(l) c_l,  c_l = (pi^2/(4 Phihat(0))) sum_a mu(a)/a^2 Phihat(l/(4 a^2 J^2)).   Check per pair, then split squares / non-squares.
import sys, math, numpy as np; from kern_m import build; from sympy import primerange, mobius
K = build(4); HE4 = lambda z: z**4 - 6 * z**2 + 3
ph = lambda eta: math.sqrt(2 * math.pi) * np.exp(-(2 * math.pi * np.asarray(eta, float)) ** 2 / 2) * HE4(2 * math.pi * np.asarray(eta, float)); PH0 = float(ph(0.0))
MU = [(a, int(mobius(a))) for a in range(1, 402, 2) if mobius(a) != 0]
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
P1 = [p for p in primerange(400, 800) if p % 4 == 1]; P3 = [p for p in primerange(400, 800) if p % 4 == 3]; TAB = {p: leg_tab(p) for p in P1 + P3}
pairs = [(p, q) for p in P1 for q in P3]
for J in (1.0, 1.5, 2.0, 3.0):
    LM = int(12 * J * J * 401**2 * 0 + 12 * J * J * 900) + 2; L = np.arange(1, LM + 1); c = np.zeros(LM)
    for a, mu in MU:
        e = L / (4 * a * a * J * J); c += mu / a**2 * np.where(e < 3, ph(np.minimum(e, 3)), 0.0)
    c *= math.pi**2 / (4 * PH0)
    issq = np.array([math.isqrt(int(l))**2 == l for l in L]); km = K['Km'](J)[0]
    print('J = %.1f: squares part of the model = %+.4f  vs  K_mix(J) = %+.4f  (expect squares part = -K_mix)' % (J, c[issq & (L % 2 == 1)].sum(), km))
    ex = []; tot = []; nsq = []
    for p, q in pairs:
        D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
        for dd in range(3, math.isqrt(KM) + 1, 2): sq[(dd * dd - 1) // 2::dd * dd] = False
        k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
        chi = TAB[p][k % p].astype(float) * TAB[q][k % q].astype(float) * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
        ex.append((w * chi).sum() / w.sum() * math.sqrt(D))
        # psi(l) = (D/l) Kronecker: 0 for even l; for odd l: (l/D) * (-1)^{(l-1)/2}  [D = 3 mod 4]; (l/D) = (l/p)(l/q)
        psi = np.where(L % 2 == 0, 0.0, TAB[p][L % p].astype(float) * TAB[q][L % q].astype(float) * np.where(((L - 1) // 2) % 2 == 1, -1.0, 1.0))
        tot.append((psi * c).sum()); nsq.append((psi * c)[~issq].sum())
    ex = np.array(ex); tot = np.array(tot); nsq = np.array(nsq)
    print('   exact vs model total: corr %.4f, mean diff %+.4f, sd diff %.4f | exact remainder (exact + K_mix): sd %.3f | model non-square part: sd %.3f, corr with exact remainder %.4f' % (np.corrcoef(ex, tot)[0, 1], (ex - tot).mean(), (ex - tot).std(), (ex + km).std(), nsq.std(), np.corrcoef(ex + km, nsq)[0, 1]), flush=True)
