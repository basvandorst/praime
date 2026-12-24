"""Finite-J prediction for the mixed-pair (cross) deficit, dual squares only, odd j (conductor 4pp'):
  per mixed pair and a:  (M / (4 a^2 sqrt D)) * [ sum_{j odd} F(j/J') ],  J' = 2 a sqrt(D/M),
  sum_{j odd} F(j/J') = (1/4) J' Fhat(0) + J' [ sum_{m>=1} Fhat(m J') - (1/2) sum_{m>=1} Fhat(m J'/2) ]   (no F(0) term).
  The J' Fhat(0) piece cancels in the Moebius sum.  Deficit contribution to (1 - g) N (absolute units):
  Delta_cross = (1/2) sum_{mixed pairs} D^{-1/2} K_mix(J_D),  J_D = sqrt(D/M),
  K_mix(J) = (pi^2/8) sum_{a odd} mu(a)/a^2 * k1(a J),  k1(J) = -(2/F(0)) * 2J * [ sum_m Fhat(2 m J) - (1/2) sum_m Fhat(m J) ].
Prints Delta_cross for P = 1999 at u = 1.3 ... 2.1; observed so far: 17.4 (1.3), 22.4 (1.5), 25.9 (1.7).  u = 1.8-2.1 registered.
"""
import math, sys, numpy as np
MEXP = 4
src = open('zkernel_theory.py').read()
exec(src[src.index('# ---- F and its Fourier transform'):src.index('AMAX = 201')])   # F, Fhat, JG, K1 machinery
from sympy import mobius
def k1(J):
    J = np.atleast_1d(J).astype(float); out = np.empty_like(J)
    for i, j in enumerate(J):
        ms = np.arange(1, int(40 / j) + 2)
        out[i] = -(2 / F0) * 2 * j * (Fhat(2 * ms * j).sum() - 0.5 * Fhat(ms * j).sum())
    return out
K1M = k1(JG)
MU = [(a, int(mobius(a))) for a in range(1, 202, 2) if mobius(a) != 0]
KM = np.zeros_like(JG)
for a, mu in MU: KM += mu / a**2 * np.interp(np.log(a * JG), np.log(JG), K1M, right=0.0)
KM *= math.pi**2 / 8
def Kmix(J): return np.interp(np.log(np.atleast_1d(J).astype(float)), np.log(JG), KM, left=KM[0], right=0.0)
print('k1(J), K_mix(J):', ', '.join('J=%g: %.3f / %.3f' % (j, k1(j)[0], Kmix(j)[0]) for j in (0.5, 1, 1.5, 2, 3, 5, 8, 12)))
P0 = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0]; Q = pr[pr >= 3].astype(float); P = int(Q[-1]); w = Q ** -0.5
c1 = Q % 4 == 1; c3 = ~c1
print('P = %d, 2 W1 W3 = %.2f' % (P, 2 * w[c1].sum() * w[c3].sum()))
print('   u      J_typ   Delta_cross_pred   observed')
obs = {1.3: 17.4, 1.5: 22.4, 1.7: 25.9}
for u in ([float(a) for a in sys.argv[2:]] or [1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1]):
    M = P ** u
    JD = np.sqrt(np.outer(Q[c1], Q[c3]) / M); ww = np.outer(w[c1], w[c3])
    d = 0.5 * (ww * Kmix(JD.ravel()).reshape(JD.shape)).sum() * 2 * 2      # both orderings; x2 = corrected Poisson prefactor X/sqrt(D) (KNOTS 9g) (p, p') and (p', p)
    print('  %4.2f  %8.2f  %14.2f   %s' % (u, P ** (1 - u / 2), d, obs.get(u, 'registered')))
