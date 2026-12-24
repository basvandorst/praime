# Does the pooled remainder R(J) depend on the size of the primes?  Bands of p, p'; m = 4; J = 1.5, 2, 3.  Pooled R = (e1 + e3)/2 + K_mix, odd R = (e1 - e3)/2 + K_odd.
import sys, math, numpy as np; from kern_m import build; from sympy import primerange
K = build(4)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
for lo, hi in ((100, 200), (200, 400), (400, 800)):
    P1 = [p for p in primerange(lo, hi) if p % 4 == 1]; P3 = [p for p in primerange(lo, hi) if p % 4 == 3]; TAB = {p: leg_tab(p) for p in P1 + P3}
    pairs = [(p, q) for p in P1 for q in P3]
    for J in (1.5, 2.0, 3.0):
        acc = {1: [0.0, 0.0], 3: [0.0, 0.0]}
        for p, q in pairs:
            D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
            for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
            k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
            chi = TAB[p][k % p].astype(float) * TAB[q][k % q].astype(float) * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
            for cls in (1, 3):
                m = (k % 4 == cls); acc[cls][0] += (w[m] * chi[m]).sum() * math.sqrt(D); acc[cls][1] += w[m].sum()
        e1 = acc[1][0] / acc[1][1]; e3 = acc[3][0] / acc[3][1]; ko, km = K['Ko'](J)[0], K['Km'](J)[0]
        print('band [%d, %d) (%d pairs) J = %.1f: pooled R %+.4f, odd R %+.4f   (R1 %+.4f, R3 %+.4f)' % (lo, hi, len(pairs), J, (e1 + e3) / 2 + km, (e1 - e3) / 2 + ko, e1 + ko + km, e3 + km - ko), flush=True)
