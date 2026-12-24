# Does the pair kernel hold at LARGE J (D >> M)?  Same-type pairs p, p' = 1 mod 4 in [100, 400], each with M = D/J^2, J = 3, 5, 8, 12, 20, 30.
# Exact pooled mean sqrt(D) E_k[(D/k)] (odd squarefree k <= 7.5 M) vs -K_same(J) (-> -1 as J -> inf).  Also mixed pairs vs -(K_mix +- K_odd) per class.
import sys, math, numpy as np; from kern_m import build; from sympy import primerange
K = build(4)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
P1 = [p for p in primerange(100, 400) if p % 4 == 1]; P3 = [p for p in primerange(100, 400) if p % 4 == 3]; TAB = {p: leg_tab(p) for p in P1 + P3}
same = [(p, q) for i, p in enumerate(P1) for q in P1[i + 1:]]; mixed = [(p, q) for p in P1 for q in P3]
for J in (3.0, 5.0, 8.0, 12.0, 20.0, 30.0):
    vals = []
    for p, q in same:
        D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
        for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
        k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); chi = TAB[p][k % p].astype(float) * TAB[q][k % q].astype(float)
        vals.append((w * chi).sum() / w.sum() * math.sqrt(D))
    vals = np.array(vals)
    e1 = []; e3 = []
    for p, q in mixed:
        D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
        for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
        k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); chi = TAB[p][k % p].astype(float) * TAB[q][k % q].astype(float) * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
        m1 = k % 4 == 1; e1.append((w[m1] * chi[m1]).sum() / w[m1].sum() * math.sqrt(D)); e3.append((w[~m1] * chi[~m1]).sum() / w[~m1].sum() * math.sqrt(D))
    e1 = np.array(e1); e3 = np.array(e3); ko, km, ks = K['Ko'](J)[0], K['Km'](J)[0], K['Ks'](J)[0]
    print('J = %4.1f (M/D = %.4f, k-range %.0f D): same-type exact %+.3f +- %.3f vs -K_same %+.3f | mixed class 1 exact %+.3f +- %.3f vs %+.3f, class 3 %+.3f +- %.3f vs %+.3f' % (J, 1 / J / J, 7.5 / J / J, vals.mean(), vals.std() / math.sqrt(len(vals)), -ks, e1.mean(), e1.std() / math.sqrt(len(e1)), -(km + ko), e3.mean(), e3.std() / math.sqrt(len(e3)), -(km - ko)), flush=True)
