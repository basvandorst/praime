# Fixed-J' test for UNBALANCED triples D' = p0 p p', p in [100, 200], p' in [600, 800], p0 = 3 (block pair that fails in situ), same-type pooled and mixed per class.
import sys, math, numpy as np; from kern_m import build; from kern_p0 import build_p0; from sympy import primerange
p0 = 3; K = build_p0(4, p0); KP = build(4)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
PA = [p for p in primerange(100, 200)]; PB = [p for p in primerange(600, 800)]; TAB = {r: leg_tab(r) for r in PA + PB + [p0]}
def chi_of(k, rs):
    chi = np.ones(len(k))
    for r in rs:
        v = TAB[r][k % r].astype(float)
        if r % 4 == 3: v = v * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
        chi *= v
    return chi
trips = [(p, q) for p in PA for q in PB]; same = [(p, q) for p, q in trips if (p0 * p * q) % 4 == 1]; mixed = [(p, q) for p, q in trips if (p0 * p * q) % 4 == 3]
for J in (1.0, 1.5, 2.0, 3.0):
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
    print('unbalanced p0 = 3, J = %.1f: same (n=%d) exact %+.3f +- %.3f | corr %+.3f | pair %+.3f || mixed (n=%d) class 1 exact %+.3f +- %.3f | corr %+.3f ; class 3 exact %+.3f +- %.3f | corr %+.3f' % (
        J, len(s), s.mean(), s.std() / math.sqrt(len(s)), -K['Ks'](J)[0], -KP['Ks'](J)[0], len(m1), m1.mean(), m1.std() / math.sqrt(len(m1)), -(K['Km'](J)[0] + K['Ko'](J)[0]), m3.mean(), m3.std() / math.sqrt(len(m3)), -(K['Km'](J)[0] - K['Ko'](J)[0])), flush=True)
