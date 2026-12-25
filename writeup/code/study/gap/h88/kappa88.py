# gapH88 referee: own recomputation of kappa_B, C_H, the head term and the finite-size factor formula vs h67's table.
import sys, numpy as np
from math import pi, sqrt, log
from scipy.integrate import quad
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h84')
from ebar import ebar
from mpmath import zeta

IB = 11.357675
QM = 40000
q = np.arange(1, QM + 1)
ph = q.copy()
for p in range(2, QM + 1):
    if ph[p - 1] == p: ph[p - 1::p] -= ph[p - 1::p] // p
ph = ph.astype(float); qf = q.astype(float)

def D_B(lam):
    s = float(np.sum(ph * ebar(qf**3 * lam)))
    s += (6 / pi**2) * 8 / (3 * lam**2) * QM**(-4) / 4   # tail q > QM with Ebar ~ 8/(3 u^2)
    return (2 / pi**2) * lam**(-2 / 3) * IB - s

CH = (4 * sqrt(2) / 3) * float(-zeta(0.5) / zeta(1.5))
print('C_H = (4 sqrt2/3)(-zeta(1/2)/zeta(3/2)) =', round(CH, 5))
for lam in [1e-8, 1e-6, 1e-4, 1e-2, 0.125]:
    d = D_B(lam); print('lam_m', lam, 'D_B', round(d, 4), 'D_B - C_H lam^-1/2', round(d - CH * lam**-0.5, 4))
# kappa_B = (2/3) 4^(-1/3) int_0^{1/8} lam^(-1/3) D_B dlam, substitution lam = u^6: integrand 6 u^3 D_B(u^6)
lo = 1e-9
val = quad(lambda u: 6 * u**3 * D_B(u**6), lo**(1/6), 0.125**(1/6), epsabs=1e-8, epsrel=1e-8, limit=300)[0]
val += 6 * CH * lo**(1/6)      # head below lo with D_B ~ C_H lam^-1/2: int 6 u^3 C_H u^-3 du = 6 C_H u
kB = (2 / 3) * 4**(-1 / 3) * val
print('kappa_B =', round(kB, 4), '(h84: 1.905)')
headc = (2 / 3) * 4**(-1 / 3) * 6 * CH
print('head coefficient =', round(headc, 4), '(h84: 2.656)')
cB = 2**(1/3) * 2 * IB / pi**2
for N, ratio_h67 in [(1e9, 0.80), (1e12, 0.86), (1e14, 0.87), (1e16, 0.89)]:
    z = 2 * (2 * N)**(1/3) + 1; A = sqrt(N); L = log(A / z)
    lam_bot = 2 / sqrt(N)
    f = 1 - (kB - headc * lam_bot**(1/6)) / (cB * L)
    f_wrong = 1 - (kB - headc * lam_bot**(1/6)) / L
    print('N=%.0e  factor (with c_B) %.3f   as printed in h84 (no c_B) %.3f   h67 %.2f' % (N, f, f_wrong, ratio_h67))
