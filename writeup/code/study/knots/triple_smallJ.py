# Small-J' behaviour of the mixed-type triple kernels (p0 = 3, 5): exact pooled and odd parts vs corrected and pair kernels at J' = 0.5, 0.7, 1.0, 1.3.
import sys, math, numpy as np; from kern_m import build; from kern_p0 import build_p0; from sympy import primerange
KP = build(4)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
PR = [p for p in primerange(100, 300)]; TAB = {r: leg_tab(r) for r in PR + [3, 5]}
def chi_of(k, rs):
    chi = np.ones(len(k))
    for r in rs:
        v = TAB[r][k % r].astype(float)
        if r % 4 == 3: v = v * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
        chi *= v
    return chi
for p0 in (3, 5):
    K = build_p0(4, p0); trips = [(p, q) for i, p in enumerate(PR) for q in PR[i + 1:]]; mixed = [(p, q) for p, q in trips if (p0 * p * q) % 4 == 3]
    for J in (0.5, 0.7, 1.0, 1.3):
        m1 = []; m3 = []
        for p, q in mixed:
            D = p0 * p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
            for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
            k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); chi = chi_of(k, (p0, p, q)); c1 = k % 4 == 1
            m1.append((w[c1] * chi[c1]).sum() / w[c1].sum() * math.sqrt(D)); m3.append((w[~c1] * chi[~c1]).sum() / w[~c1].sum() * math.sqrt(D))
        m1 = np.array(m1); m3 = np.array(m3); pooled = -(m1 + m3) / 2; odd = -(m1 - m3) / 2
        print('p0 = %d J = %.1f (n=%d): exact K_mix %+.3f +- %.3f [corr %+.3f, pair %+.3f] | exact K_odd %+.3f +- %.3f [corr %+.3f, pair %+.3f]' % (p0, J, len(m1), pooled.mean(), pooled.std() / math.sqrt(len(m1)), K['Km'](J)[0], KP['Km'](J)[0], odd.mean(), odd.std() / math.sqrt(len(m1)), K['Ko'](J)[0], KP['Ko'](J)[0]), flush=True)
