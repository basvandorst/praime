# Exact pair-averaged check of the odd and mixed kernels at fixed J for both windows: for mixed pairs D = pp' (p = 1, p' = 3 mod 4, p, p' in [150, 300]),
# window Phi_m(k/M) with M = D/J^2, odd squarefree k <= 7.5 M, per class k mod 4:  sqrt(D) E_k[(D/k)]  vs  -(K_odd +- K_mix)(J).
import sys, math, numpy as np; from kern_m import build
from sympy import primerange
P1 = [p for p in primerange(150, 300) if p % 4 == 1]; P3 = [p for p in primerange(150, 300) if p % 4 == 3]
pairs = [(p, q) for p in P1 for q in P3]; print('%d mixed pairs' % len(pairs))
for MEXP in (4, 6):
    K = build(MEXP); print('m = %d: F0 = %.3f, Fhat0 = %.4f' % (MEXP, K['F0'], K['FH0']))
    for J in (0.7, 1.0, 1.5, 2.0, 3.0):
        acc = {1: [0.0, 0.0], 3: [0.0, 0.0]}
        for p, q in pairs:
            D = p * q; M = D / J / J; KM = int(7.5 * M) + 1; k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
            for d in range(3, math.isqrt(KM) + 1, 2):
                dd = d * d   # k = 1 + 2i; k % dd == 0 first at i = (dd - 1)/2, then every dd
                i0 = (dd - 1) // 2; sq[i0::dd] = False
            k = k[sq]; w = (k / M) ** MEXP * np.exp(-(k / M) ** 2 / 2)
            # Jacobi (D/k) = (p/k)(q/k) via tables of (k mod p / p) and reciprocity: (p/k) = (k/p)(-1)^{((p-1)/2)((k-1)/2)}
            def leg_tab(r):
                t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; return t
            tp, tq = leg_tab(p), leg_tab(q); kk = ((k - 1) // 2) % 2   # (k-1)/2 parity
            chi = tp[k % p].astype(float) * tq[k % q].astype(float) * np.where(kk == 1, -1.0, 1.0)   # p = 1 mod 4 gives no sign; q = 3 mod 4 gives (-1)^{(k-1)/2}
            for cls in (1, 3):
                m = (k % 4 == cls); acc[cls][0] += (w[m] * chi[m]).sum() * math.sqrt(D); acc[cls][1] += w[m].sum()
        e1 = acc[1][0] / acc[1][1]; e3 = acc[3][0] / acc[3][1]
        ko, km = K['Ko'](J)[0], K['Km'](J)[0]
        print('  J = %.1f: exact sqrtD E[(D/k)]: class 1 %+.4f, class 3 %+.4f  |  predicted: class 1 %+.4f, class 3 %+.4f  |  odd part exact %+.4f pred %+.4f, mixed part exact %+.4f pred %+.4f' % (J, e1, e3, -(ko + km), -(ko - km), -(e1 + e3) / 2, ko, -(e1 - e3) / 2, km), flush=True)
