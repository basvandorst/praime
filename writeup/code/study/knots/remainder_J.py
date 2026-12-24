# Remainder R(J) = exact pair-averaged sqrt(D) E_k[(D/k)] minus the kernel prediction, per class, as a function of J, for both windows,
# with more pairs (p, p' in [100, 400]) and a finer J grid.  Also the pooled (all odd k) remainder = class-independent part.
import sys, math, numpy as np; from kern_m import build; from sympy import primerange
P1 = [p for p in primerange(100, 400) if p % 4 == 1]; P3 = [p for p in primerange(100, 400) if p % 4 == 3]
pairs = [(p, q) for p in P1 for q in P3]; print('%d mixed pairs' % len(pairs), flush=True)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
TAB = {p: leg_tab(p) for p in P1 + P3}
for MEXP in (4, 6):
    K = build(MEXP)
    for J in (0.5, 0.7, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0):
        acc = {1: [0.0, 0.0], 3: [0.0, 0.0]}
        for p, q in pairs:
            D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
            for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
            k = k[sq]; w = (k / M) ** MEXP * np.exp(-(k / M) ** 2 / 2)
            chi = TAB[p][k % p].astype(float) * TAB[q][k % q].astype(float) * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
            for cls in (1, 3):
                m = (k % 4 == cls); acc[cls][0] += (w[m] * chi[m]).sum() * math.sqrt(D); acc[cls][1] += w[m].sum()
        e1 = acc[1][0] / acc[1][1]; e3 = acc[3][0] / acc[3][1]; ko, km = K['Ko'](J)[0], K['Km'](J)[0]
        print('m = %d J = %.2f: class1 exact %+.4f pred %+.4f R1 %+.4f | class3 exact %+.4f pred %+.4f R3 %+.4f | pooled R %+.4f, odd R %+.4f' % (MEXP, J, e1, -(ko + km), e1 + ko + km, e3, -(km - ko), e3 + km - ko, (e1 + e3) / 2 + km, (e1 - e3) / 2 + ko), flush=True)
