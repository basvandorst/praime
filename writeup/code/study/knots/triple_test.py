# Does the pair kernel apply to D' = p0 p p' with a SMALL fixed prime p0?  Exact class means sqrt(D') E_k[(D'/k)] at fixed J' = sqrt(D'/M) for triples
# with p, p' in [400, 800) chosen so that D' = 1 mod 4 (same type: both p, p' = 1 mod 4 if p0 = 1 mod 4; one of each if p0 = 3 mod 4 ... D' = p0 p p' = 1 mod 4),
# pooled over classes, versus -K_same(J').  The Möbius indices a with p0 | a and dual squares j with p0 | j are excluded in the exact sum: expect a p0-dependent factor.
import sys, math, numpy as np; from kern_m import build; from sympy import primerange
K = build(4)
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
P1 = [p for p in primerange(400, 800) if p % 4 == 1]; P3 = [p for p in primerange(400, 800) if p % 4 == 3]
for p0 in (3, 5, 11, 29):
    if p0 % 4 == 1: trip = [(p, q) for i, p in enumerate(P1) for q in P1[i + 1:]][:400]
    else: trip = [(p, q) for p in P1 for q in P3][:400]
    TAB = {r: leg_tab(r) for r in set([p for t in trip for p in t] + [p0])}
    for J in (1.0, 2.0, 3.0):
        vals = []
        for p, q in trip:
            D = p0 * p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
            for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
            k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
            # (D'/k) = (p0/k)(p/k)(q/k), (r/k) = (k/r) * (-1)^{((k-1)/2)((r-1)/2)}
            chi = np.ones(len(k))
            for r in (p0, p, q):
                v = TAB[r][k % r].astype(float)
                if r % 4 == 3: v = v * np.where(((k - 1) // 2) % 2 == 1, -1.0, 1.0)
                chi *= v
            vals.append((w * chi).sum() / w.sum() * math.sqrt(D))
        vals = np.array(vals); ks = K['Ks'](J)[0]
        print('p0 = %2d, J = %.1f: exact mean %+.4f +- %.4f  vs  -K_same %+.4f   ratio %.3f' % (p0, J, vals.mean(), vals.std() / math.sqrt(len(vals)), -ks, vals.mean() / -ks), flush=True)
