# Random-sign model of the per-pair non-square remainder:  sqrt(D) E_k[(D/k)] - kernel = sum_{l ns} chi_D(l) c_l(J),
#   c_l(J) = (pi^2 / (2 Phihat(0))) sum_{a odd sqfree} mu(a)/a^2 [Phihat(l/(a^2 J^2)) - (chi_D(2)/2) Phihat(l/(2 a^2 J^2))],
# chi_D(l) = +-1 iid for non-square l (l not a square or twice a square), chi_D(2) = +-1 by D mod 8 (averaged).  Predicted sd(J) = sqrt(sum_l c_l^2).
import math, numpy as np; from sympy import mobius
HE = {4: lambda z: z**4 - 6 * z**2 + 3, 6: lambda z: -z**6 + 15 * z**4 - 45 * z**2 + 15}
MU = [(a, int(mobius(a))) for a in range(1, 402, 2) if mobius(a) != 0]
for MEXP in (4, 6):
    ph = lambda eta: math.sqrt(2 * math.pi) * np.exp(-(2 * math.pi * eta) ** 2 / 2) * HE[MEXP](2 * math.pi * np.asarray(eta, float)); PH0 = float(ph(0.0))
    out = []
    for J in (0.5, 0.7, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0):
        L = np.arange(1, int(3 * J * J * 900) + 2)   # l beyond 3 J^2 a^2 with a > 30 contribute < 1e-6 to the variance
        issq = lambda n: np.array([math.isqrt(int(x))**2 == x for x in n])
        ns = ~(issq(L) | ((L % 2 == 0) & issq(L // 2)))
        var = 0.0
        for chi2 in (1.0, -1.0):
            c = np.zeros(len(L))
            for a, mu in MU:
                e = L / (a * a * J * J); m = e < 3.0
                if not m.any(): break
                c[m] += mu / a**2 * (ph(e[m]) - 0.5 * chi2 * ph(e[m] / 2))
            c *= math.pi**2 / (2 * PH0); var += 0.5 * (c[ns] ** 2).sum()
        out.append((J, math.sqrt(var)))
    print('m = %d: predicted per-pair sd of the non-square remainder: ' % MEXP + ', '.join('J=%.2f: %.3f' % t for t in out), flush=True)
print('measured m = 4 (remainder_se.log, class-1 / class-3 pooled over bands): J=1.0: 0.45/0.51, J=1.5: 0.85/1.50, J=2.0: 3.2/3.4, J=3.0: 3.9/4.0')
