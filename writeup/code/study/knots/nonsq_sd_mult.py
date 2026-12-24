# Multiplicative random model (Rademacher at primes, chi(2) included) of the per-pair non-square remainder of the POOLED (all odd k) mean:
#   sqrt(D) E_k[(D/k)] - K_mix = sum_{l != square} chi_D(l) d_l,   d_l = (pi^2/(2 Phihat(0))) sum_a mu(a)/a^2 [Phihat(l/(a^2 J^2)) - (1/2)[2|l] Phihat(l/(4 a^2 J^2))]
#   Var = sum_{s > 1 squarefree} ( sum_t d_{s t^2} )^2      (E[chi(l1) chi(l2)] = 1 iff l1 l2 is a square).
# Compare: measured pooled sd (remainder_se.log, band-independent): J = 1: 0.31, 1.5: 0.92, 2: 2.22, 3: 2.7.  Diagonal model gave 0.145, 0.45, 0.96, 3.19.
import math, numpy as np; from sympy import mobius, factorint
HE = {4: lambda z: z**4 - 6 * z**2 + 3, 6: lambda z: -z**6 + 15 * z**4 - 45 * z**2 + 15}
MU = [(a, int(mobius(a))) for a in range(1, 402, 2) if mobius(a) != 0]
def core(n):
    s = 1
    for p, e in factorint(int(n)).items():
        if e % 2: s *= p
    return s
LMAX = 40000; CORE = np.array([core(l) for l in range(1, LMAX + 1)])
for MEXP in (4, 6):
    ph = lambda eta: math.sqrt(2 * math.pi) * np.exp(-(2 * math.pi * np.asarray(eta, float)) ** 2 / 2) * HE[MEXP](2 * math.pi * np.asarray(eta, float)); PH0 = float(ph(0.0))
    res = []
    for J in (0.7, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0):
        L = np.arange(1, min(LMAX, int(3 * J * J * 900) + 2) + 1); d = np.zeros(len(L)); ev = (L % 2 == 0)
        for a, mu in MU:
            e = L / (a * a * J * J); d += mu / a**2 * (np.where(e < 3, ph(np.minimum(e, 3)), 0.0) - 0.5 * ev * np.where(e / 4 < 3, ph(np.minimum(e / 4, 3)), 0.0))
        d *= math.pi**2 / (2 * PH0); c = CORE[:len(L)]
        var_diag = (d[c > 1] ** 2).sum(); var_mult = sum(d[c == s].sum() ** 2 for s in np.unique(c[c > 1]))
        res.append((J, math.sqrt(var_diag), math.sqrt(var_mult)))
    print('m = %d: J, sd diagonal, sd multiplicative: ' % MEXP + '; '.join('%.2f: %.3f, %.3f' % t for t in res), flush=True)
