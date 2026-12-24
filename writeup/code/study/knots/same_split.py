# Class split (k = 1 vs 3 mod 4) for SAME-TYPE objects D = 1 mod 4 at fixed J: (a) pairs p, p' = 1 mod 4 in [100,400]; (b) pairs both = 3 mod 4;
# (c) triples 3 p p' with p = 1, p' = 3 mod 4; (d) triples 5 p p' with p, p' = 1 mod 4.  Exact sqrt(D) E_k[(D/k) | class]; pooled vs -K_same (pair) / corrected.
import sys, math, numpy as np; from kern_m import build; from kern_p0 import build_p0; from sympy import primerange
KP = build(4); K3 = build_p0(4, 3); K5 = build_p0(4, 5)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
P1 = [p for p in primerange(100, 400) if p % 4 == 1]; P3 = [p for p in primerange(100, 400) if p % 4 == 3]; TAB = {r: leg_tab(r) for r in P1 + P3 + [3, 5]}
def chi_of(k, rs):
    chi = np.ones(len(k))
    for r in rs:
        v = TAB[r][k % r].astype(float)
        if r % 4 == 3: v = v * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
        chi *= v
    return chi
sets = {'pairs 1x1': [(p, q) for i, p in enumerate(P1) for q in P1[i + 1:]], 'pairs 3x3': [(p, q) for i, p in enumerate(P3) for q in P3[i + 1:]],
        'triples 3x(1x3)': [(3, p, q) for p in P1 for q in P3][:400], 'triples 5x(1x1)': [(5, p, q) for i, p in enumerate(P1) for q in P1[i + 1:]]}
for name, lst in sets.items():
    for J in (0.7, 1.0, 1.5, 2.0, 3.0):
        m1 = []; m3 = []
        for rs in lst:
            D = int(np.prod(rs)); M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
            for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
            k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); chi = chi_of(k, rs); c1 = k % 4 == 1
            m1.append((w[c1] * chi[c1]).sum() / w[c1].sum() * math.sqrt(D)); m3.append((w[~c1] * chi[~c1]).sum() / w[~c1].sum() * math.sqrt(D))
        m1 = np.array(m1); m3 = np.array(m3); n = len(m1)
        kref = KP['Ks'](J)[0] if name.startswith('pairs') else (K3['Ks'](J)[0] if '3x' in name else K5['Ks'](J)[0])
        print('%-16s J = %.1f (n=%d): pooled exact %+.3f +- %.3f vs -K %+.3f | class split (c1 - c3)/2 = %+.3f +- %.3f' % (name, J, n, (m1 + m3).mean() / 2, (m1 + m3).std() / 2 / math.sqrt(n), -kref, (m1 - m3).mean() / 2, (m1 - m3).std() / 2 / math.sqrt(n)), flush=True)
