# Same-class pairs (p, p' = 1 mod 4): exact dual expansion per pair, with the deterministic part = sum_{l=j^2} c_l + sum_{l=2j^2} c2_l (9m: -2K + K),
# and the u = 1.2 excess decomposed on the dual side.  Part 1: refund check and spread at fixed J (band [400,800)).  Part 2: P = 397, u = 1.2, 1.3, 1.4:
# kernel units of the non-square pair sum, split by l-class, compared with the observed excess (kernel - exact) +0.094, +0.042, +0.012.
import sys, math, numpy as np; from kern_m import build; from sympy import primerange, mobius, factorint
K = build(4); HE4 = lambda z: z**4 - 6 * z**2 + 3
ph = lambda eta: math.sqrt(2 * math.pi) * np.exp(-(2 * math.pi * np.asarray(eta, float)) ** 2 / 2) * HE4(2 * math.pi * np.asarray(eta, float)); PH0 = float(ph(0.0))
AMAX = 201; MU = [(a, int(mobius(a))) for a in range(1, AMAX + 1, 2) if mobius(a) != 0]
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
def coeffs(J, LM):
    L = np.arange(1, LM + 1); c = np.zeros(LM); c2 = np.zeros(LM)
    for a, mu in MU:
        e = L / (a * a * J * J); c += mu / a**2 * np.where(e < 3, ph(np.minimum(e, 3)), 0.0); c2 += mu / a**2 * np.where(e / 2 < 3, ph(np.minimum(e / 2, 3)), 0.0)
    return L, c * math.pi**2 / (2 * PH0), c2 * (-0.5 * math.pi**2 / (2 * PH0))
def core(n):
    s = 1
    for p, e in factorint(int(n)).items():
        if e % 2: s *= p
    return s
# ---- Part 1
P1 = [p for p in primerange(400, 800) if p % 4 == 1]; TAB = {p: leg_tab(p) for p in P1}; pairs = [(p, q) for i, p in enumerate(P1) for q in P1[i + 1:]]
for J in (1.0, 1.5, 2.0, 3.0):
    LM = int(6 * J * J * AMAX**2) + 2; L, c, c2 = coeffs(J, LM); issq = np.array([math.isqrt(int(l))**2 == l for l in L]); is2sq = (L % 2 == 0) & np.array([math.isqrt(int(l) // 2)**2 == l // 2 for l in L])
    det = c[issq].sum() + c2[is2sq].sum(); ks = K['Ks'](J)[0]
    ex = []; ns = []
    for p, q in pairs:
        D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
        for dd in range(3, math.isqrt(KM) + 1, 2): sq[(dd * dd - 1) // 2::dd * dd] = False
        k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); chi = TAB[p][k % p].astype(float) * TAB[q][k % q].astype(float)
        ex.append((w * chi).sum() / w.sum() * math.sqrt(D))
        chiL = TAB[p][L % p].astype(float) * TAB[q][L % q].astype(float); chi2 = chiL[1]; term = chiL * (c + chi2 * c2)
        ns.append(term.sum() - det)
    ex = np.array(ex); ns = np.array(ns)
    # multiplicative spread model: the random part is sum_l chi(l) c_l (l != square) + chi(2) sum_l chi(l) c2_l (2l != square) = sum_n chi(n) e_n with e_n = c_n [n odd or even] + c2_{n/2} [n even]
    e = c.copy(); e[1::2] += c2[: LM // 2]     # n even: n = 2l -> add c2_l   (index n-1 = 2l-1 -> position 1::2 holds n = 2, 4, 6, ...)
    cr = np.array([core(n) for n in L]); var = sum(e[cr == s].sum() ** 2 for s in np.unique(cr[cr > 1]))
    print('J = %.1f: deterministic part %+.4f (squares %+.4f, 2j^2 refund %+.4f) vs -K_same %+.4f | exact mean %+.4f +- %.4f | remainder sd exact %.3f, dual %.3f, corr %.4f | multiplicative model sd %.3f' % (J, det, c[issq].sum(), c2[is2sq].sum(), -ks, ex.mean(), ex.std() / math.sqrt(len(ex)), (ex + ks).std(), ns.std(), np.corrcoef(ex + ks, ns)[0, 1], math.sqrt(var)), flush=True)
# ---- Part 2: P = 397
P0 = 397; Q = [p for p in primerange(3, P0 + 1) if p % 4 == 1]; TAB = {p: leg_tab(p) for p in Q}; N = len(Q); w = np.array(Q, float) ** -0.5; W2 = w.sum()**2 - (w * w).sum()
obs = {1.2: 0.094, 1.3: 0.042, 1.4: 0.012}
for u in (1.2, 1.3, 1.4):
    M = P0 ** u; bins = {'squares': 0.0, '2j^2': 0.0, 'ns l<=3': 0.0, 'ns 3<l<=10': 0.0, 'ns 10<l<=100': 0.0, 'ns l>100': 0.0}
    for i, p in enumerate(Q):
        for q in Q[i + 1:]:
            D = p * q; J = math.sqrt(D / M); LM = int(6 * J * J * AMAX**2) + 2; L, c, c2 = coeffs(J, LM)
            chiL = TAB[p][L % p].astype(float) * TAB[q][L % q].astype(float); chi2 = chiL[1]; term = chiL * (c + chi2 * c2)   # = sqrt(D) E_k[(D/k)] per pair (dual side)
            wt = 2 / math.sqrt(D) / W2 * N   # pair weight (both orders) in kernel units: deficit per pair enters as -(1/sqrt D) * term... sign below
            issq = np.array([math.isqrt(int(l))**2 == l for l in L]); is2 = (L % 2 == 0) & np.array([math.isqrt(int(l) // 2)**2 == l // 2 for l in L])
            bins['squares'] += wt * c[issq].sum(); bins['2j^2'] += wt * c2[is2].sum()
            r = term.copy(); r[issq] -= c[issq]; r -= np.where(is2, c2, 0.0) * 1.0   # non-square (random) part per frequency index
            # note: chi(2j^2) = 1 so term[is2] = c[is2] + c2[is2]*chi2 ... keep only the deterministic c2 part out: r[is2] = c[is2]*1 + chi2*c2[is2] - c2[is2]... (approximation noted)
            for lo, hi, key in ((0, 3, 'ns l<=3'), (3, 10, 'ns 3<l<=10'), (10, 100, 'ns 10<l<=100'), (100, 10**9, 'ns l>100')):
                m = (L > lo) & (L <= hi); bins[key] += wt * r[m].sum()
    tot = sum(bins.values())
    print('P = 397, u = %.1f: dual-side pair sum in kernel units (E[S^2] contribution, sign +): ' % u + ', '.join('%s %+.4f' % kv for kv in bins.items()) + ' | total %+.4f; kernel part (squares + refund) %+.4f; non-square part %+.4f vs observed excess (kernel - exact) %+.3f' % (tot, bins['squares'] + bins['2j^2'], tot - bins['squares'] - bins['2j^2'], obs[u]), flush=True)
