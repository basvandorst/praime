# Derivation of the per-pair spread law (mixed pairs, pooled over odd k): Var_pairs[ sum_{l ns} psi_D(l) c_l ] = sum_{l1 l2 = square} c_l1 c_l2  (E psi_D(n) -> 0 for n non-square)
#   = sum_{s > 1 odd squarefree} ( sum_t c_{s t^2} )^2,   c_l = (pi^2/(4 Phihat(0))) sum_a mu(a)/a^2 Phihat(l/(4 a^2 J^2)), odd l only.   Measured (m = 4): 0.31, 0.92, 2.22, 2.65 at J = 1, 1.5, 2, 3.
import math, numpy as np; from sympy import mobius, factorint
HE = {4: lambda z: z**4 - 6 * z**2 + 3, 6: lambda z: -z**6 + 15 * z**4 - 45 * z**2 + 15}
MU = [(a, int(mobius(a))) for a in range(1, 402, 2) if mobius(a) != 0]
def core(n):
    s = 1
    for p, e in factorint(int(n)).items():
        if e % 2: s *= p
    return s
LMAX = 120000; CORE = np.array([core(l) for l in range(1, LMAX + 1)])
for MEXP in (4, 6):
    ph = lambda eta: math.sqrt(2 * math.pi) * np.exp(-(2 * math.pi * np.asarray(eta, float)) ** 2 / 2) * HE[MEXP](2 * math.pi * np.asarray(eta, float)); PH0 = float(ph(0.0))
    res = []
    for J in (1.0, 1.5, 2.0, 3.0):
        LM = min(LMAX, int(12 * J * J * 900) + 2); L = np.arange(1, LM + 1); c = np.zeros(LM)
        for a, mu in MU:
            e = L / (4 * a * a * J * J); c += mu / a**2 * np.where(e < 3, ph(np.minimum(e, 3)), 0.0)
        c *= math.pi**2 / (4 * PH0); c[L % 2 == 0] = 0.0; cr = CORE[:LM]
        var = sum(c[cr == s].sum() ** 2 for s in np.unique(cr[cr > 1])); diag = (c[cr > 1] ** 2).sum()
        res.append((J, math.sqrt(var), math.sqrt(diag)))
    print('m = %d: J: sd (multiplicative), sd (diagonal only): ' % MEXP + '; '.join('%.1f: %.3f, %.3f' % t for t in res), flush=True)
print('measured m = 4 pooled: 1.0: 0.31, 1.5: 0.92, 2.0: 2.22, 3.0: 2.65-2.7;  m = 6 pooled: 0.28, 0.45, 2.20, 2.83')
