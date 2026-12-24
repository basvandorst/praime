# u = 1.2 excess on the dual side, Möbius indices a = 1, 3 (9p: these carry the excess), decomposed by dual frequency.  Same-class pairs p, p' = 1 mod 4, p != p' <= P.
# Per pair, J = sqrt(pp'/M):  sqrt(D) E_k[(D/k)] = sum_a mu(a) (pi^2/(2 F0 a^2)) sum_l chi_D(l) [Phihat(l/(a^2 J^2)) - (1/2) chi_D(2) Phihat(l/(2 a^2 J^2))].
# Kernel units: contribution to (kernel - exact) = + sum_{p != p'} (pp')^{-1/2} NS_{pp'} / W^2, NS = non-square part (l = j^2 of the first and l = 2j^2 of the second term removed).
import sys, math, numpy as np; from sympy import primerange, mobius
HE4 = lambda z: z**4 - 6 * z**2 + 3
ph = lambda eta: math.sqrt(2 * math.pi) * np.exp(-(2 * math.pi * np.asarray(eta, float)) ** 2 / 2) * HE4(2 * math.pi * np.asarray(eta, float)); PH0 = float(ph(0.0))
def leg_tab(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
P0 = int(sys.argv[1])
Q = [p for p in primerange(3, P0 + 1) if p % 4 == 1]; TAB = {p: leg_tab(p) for p in Q}; N = len(Q); w = np.array(Q, float) ** -0.5; W2 = w.sum()**2 - (w * w).sum()
AS = [int(x) for x in sys.argv[3].split(',')]; us = [float(x) for x in sys.argv[4:]]; LMAX = int(sys.argv[2]); L = np.arange(1, LMAX + 1); issq = np.array([math.isqrt(int(l))**2 == l for l in L]); is2 = (L % 2 == 0) & np.array([math.isqrt(int(l) // 2)**2 == l // 2 for l in L])
edges = [(1, 1), (2, 3), (4, 10), (11, 30), (31, 100), (101, 1000), (1001, 10000), (10001, LMAX)]
for u in us:
    M = P0 ** u; res = {}
    for a in AS:
        mu = int(mobius(a)); bins = np.zeros(len(edges)); det_sq = 0.0; det_2 = 0.0; chi2_part = 0.0
        for i, p in enumerate(Q):
            for q in Q[i + 1:]:
                D = p * q; J = math.sqrt(D / M); e = L / (a * a * J * J)
                if e[-1] < 3.0: print('warning: LMAX too small for pair', p, q, 'a', a); 
                c = mu * math.pi**2 / (2 * PH0 * a * a) * np.where(e < 3, ph(np.minimum(e, 3)), 0.0); c2 = -0.5 * mu * math.pi**2 / (2 * PH0 * a * a) * np.where(e / 2 < 3, ph(np.minimum(e / 2, 3)), 0.0)
                chiL = TAB[p][L % p].astype(float) * TAB[q][L % q].astype(float); chi2 = chiL[1]
                wt = 2.0 / math.sqrt(D) / W2
                det_sq += wt * c[issq].sum(); det_2 += wt * c2[is2].sum()
                r = chiL * c; r[issq] = 0.0; r2 = chi2 * chiL * c2; r2[is2] = 0.0; chi2_part += wt * r2.sum(); rr = r + r2
                for bi, (lo, hi) in enumerate(edges): bins[bi] += wt * rr[(L >= lo) & (L <= hi)].sum()
        res[a] = (bins, det_sq, det_2, chi2_part)
        print('P = %d u = %.1f a = %d: deterministic (squares %+.4f, 2j^2 %+.4f -> %+.4f) | non-square total %+.4f [chi(2)-terms %+.4f] | by l: ' % (P0, u, a, det_sq, det_2, det_sq + det_2, bins.sum(), chi2_part) + ', '.join('[%d-%d] %+.4f' % (lo, hi, b) for (lo, hi), b in zip(edges, bins)), flush=True)
    print('   => (kernel - exact) from non-squares, a in %s: %+.4f; cumulative by a: %s  (observed: P = 397: 0.094/0.042/0.012 at u = 1.2/1.3/1.4; P = 1997: 0.040/0.010/0.001)' % (AS, sum(res[a][0].sum() for a in AS), ', '.join('a<=%d: %+.4f' % (a, sum(res[b][0].sum() for b in AS if b <= a)) for a in AS)), flush=True)
