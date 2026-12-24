# Per-pair remainders: mean and standard error over pairs, per band and J (m = 4).  Is the pooled remainder a nonzero mean or pair noise?
import sys, math, numpy as np; from kern_m import build; from sympy import primerange
K = build(4)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
for lo, hi in ((100, 200), (200, 400), (400, 800)):
    P1 = [p for p in primerange(lo, hi) if p % 4 == 1]; P3 = [p for p in primerange(lo, hi) if p % 4 == 3]; TAB = {p: leg_tab(p) for p in P1 + P3}
    pairs = [(p, q) for p in P1 for q in P3]
    for J in (1.0, 1.5, 2.0, 3.0):
        ko, km = K['Ko'](J)[0], K['Km'](J)[0]; r1 = []; r3 = []
        for p, q in pairs:
            D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
            for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
            k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
            chi = TAB[p][k % p].astype(float) * TAB[q][k % q].astype(float) * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
            m1 = k % 4 == 1; m3 = ~m1
            e1 = (w[m1] * chi[m1]).sum() / w[m1].sum() * math.sqrt(D); e3 = (w[m3] * chi[m3]).sum() / w[m3].sum() * math.sqrt(D)
            r1.append(e1 + ko + km); r3.append(e3 + km - ko)
        r1 = np.array(r1); r3 = np.array(r3); pooled = (r1 + r3) / 2; odd = (r1 - r3) / 2; n = len(pairs)
        print('band [%d, %d) n = %d J = %.1f: per-pair sd: class1 %.3f class3 %.3f | pooled R mean %+.4f +- %.4f | odd R mean %+.4f +- %.4f' % (lo, hi, n, J, r1.std(), r3.std(), pooled.mean(), pooled.std() / math.sqrt(n), odd.mean(), odd.std() / math.sqrt(n)), flush=True)
