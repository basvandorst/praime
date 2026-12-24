# Large-J' class splits of triples with p0 = 3: mixed-type (K_odd^(3)) and same-type (K_odd4^(3)) at J' = 5, 8, 12, with p, p' in [100, 700]; direct kernels vs exact.
import sys, math, numpy as np; from kern_direct import build_odd; from sympy import primerange
p0 = 3; KO = build_odd((p0,))
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
PR = [p for p in primerange(100, 700)]; TAB = {r: leg_tab(r) for r in PR + [p0]}
trips = [(p, q) for i, p in enumerate(PR) for q in PR[i + 1:]]
mixed = [(p, q) for p, q in trips if (p0 * p * q) % 4 == 3]; same = [(p, q) for p, q in trips if (p0 * p * q) % 4 == 1]
def split_of(lst, J):
    out = []
    for p, q in lst:
        D = p0 * p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
        for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
        k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); chi = np.ones(len(k))
        for r in (p0, p, q):
            v = TAB[r][k % r].astype(float)
            if r % 4 == 3: v = v * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
            chi *= v
        c1 = k % 4 == 1; out.append(((w[c1] * chi[c1]).sum() / w[c1].sum() - (w[~c1] * chi[~c1]).sum() / w[~c1].sum()) / 2 * math.sqrt(D))
    return np.array(out)
for J in (5.0, 8.0, 12.0):
    sm = split_of(mixed, J); ss = split_of(same, J)
    print('p0 = 3 J = %.0f: mixed (n=%d) exact split %+.3f +- %.3f vs -K_odd^(3) direct %+.3f | same-type (n=%d) exact split %+.3f +- %.3f vs -K_odd4^(3) direct %+.3f' % (J, len(sm), sm.mean(), sm.std() / math.sqrt(len(sm)), -KO['Ko'](J)[0], len(ss), ss.mean(), ss.std() / math.sqrt(len(ss)), -KO['Ko4'](J)[0]), flush=True)
