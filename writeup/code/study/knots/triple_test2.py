# Fixed-J' test of the small-prime-corrected kernels on triples D' = p0 p p' (p, p' in [100, 400]), p0 = 3, 5: same-type (D' = 1 mod 4) pooled vs -K_same^(p0);
# mixed-type (D' = 3 mod 4) per class k mod 4 vs -(K_mix^(p0) + s_c K_odd^(p0)).  Pair kernels (uncorrected) printed for comparison.
import sys, math, numpy as np; from kern_m import build; from kern_p0 import build_p0; from sympy import primerange
KP = build(4)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
PR = [p for p in primerange(100, 400)]; TAB = {r: leg_tab(r) for r in PR + [3, 5]}
def chi_of(k, rs):
    chi = np.ones(len(k))
    for r in rs:
        v = TAB[r][k % r].astype(float)
        if r % 4 == 3: v = v * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
        chi *= v
    return chi
for p0 in (3, 5):
    K = build_p0(4, p0)
    trips = [(p, q) for i, p in enumerate(PR) for q in PR[i + 1:]]
    same = [(p, q) for p, q in trips if (p0 * p * q) % 4 == 1]; mixed = [(p, q) for p, q in trips if (p0 * p * q) % 4 == 3]
    for J in (1.0, 2.0, 3.0, 5.0, 8.0):
        out = {'same': [], 'm1': [], 'm3': []}
        for kind, lst in (('same', same), ('mixed', mixed)):
            for p, q in lst:
                D = p0 * p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
                for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
                k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); chi = chi_of(k, (p0, p, q))
                if kind == 'same': out['same'].append((w * chi).sum() / w.sum() * math.sqrt(D))
                else:
                    m1 = k % 4 == 1; out['m1'].append((w[m1] * chi[m1]).sum() / w[m1].sum() * math.sqrt(D)); out['m3'].append((w[~m1] * chi[~m1]).sum() / w[~m1].sum() * math.sqrt(D))
        s = np.array(out['same']); m1 = np.array(out['m1']); m3 = np.array(out['m3'])
        print('p0 = %d J = %.1f: same-type (n=%d) exact %+.3f +- %.3f | corrected -K %+.3f | pair -K %+.3f || mixed (n=%d) class 1 exact %+.3f +- %.3f | corr %+.3f | pair %+.3f ; class 3 exact %+.3f +- %.3f | corr %+.3f | pair %+.3f' % (
            p0, J, len(s), s.mean(), s.std() / math.sqrt(len(s)), -K['Ks'](J)[0], -KP['Ks'](J)[0], len(m1), m1.mean(), m1.std() / math.sqrt(len(m1)), -(K['Km'](J)[0] + K['Ko'](J)[0]), -(KP['Km'](J)[0] + KP['Ko'](J)[0]), m3.mean(), m3.std() / math.sqrt(len(m3)), -(K['Km'](J)[0] - K['Ko'](J)[0]), -(KP['Km'](J)[0] - KP['Ko'](J)[0])), flush=True)
