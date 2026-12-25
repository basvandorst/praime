# The finite-size constant of the hyperbola band: B_model(N) = c'_B N^(1/3) ln(A/xmin) - kappa_B N^(1/3) + o(N^(1/3)).
# Per slope sigma the directions are q = 1, 2, ... with lam_q = q^3 lam_m, lam_m = 2 sigma^(3/2)/sqrt N; the continuum law
# replaces sum_q phi(q) f(q^3 lam_m) by (6/pi^2) int_0^inf q f(q^3 lam_m) dq. Deficit per slope: D(lam_m).
# Integrating over sigma (dsigma = (2/3)(N/4)^(1/3) lam_m^(-1/3) dlam_m) up to lam_top = 2N/xmin^3 -> 1/8:
#   kappa = (2/3) 4^(-1/3) int_0^(1/8) lam^(-1/3) D(lam) dlam.
import numpy as np
from math import pi, sqrt
from scipy.integrate import quad
from ebar import ebar, pedge_fast, pedge

def phi_table(n):
    ph = np.arange(n + 1)
    for p in range(2, n + 1):
        if ph[p] == p: ph[p::p] -= ph[p::p] // p
    return ph
QM = 20000
PH = phi_table(QM)[1:].astype(float)
QS = np.arange(1, QM + 1, dtype=float)

def cont(f, lam_m):
    # (6/pi^2) int_0^inf q f(q^3 lam_m) dq = (6/pi^2) (1/3) lam_m^(-2/3) int_0^inf l^(-1/3) f(l) dl
    # use the known weighted integrals: I_B = 11.357675, I = 2.7125216978
    return None

IB = 11.357675; I = 2.7125216978
def D(lam_m, f, Iw):
    s = np.sum(PH * f(QS ** 3 * lam_m))
    # tail q > QM: f ~ 8/(3 lam^2): sum phi(q) 8/(3 q^6 lam_m^2) ~ (6/pi^2) int_QM^inf q * 8/(3 q^6 lam^2) dq
    s += (6 / pi ** 2) * 8 / (3 * lam_m ** 2) * QM ** (-4) / 4
    c = (6 / pi ** 2) * (1 / 3) * lam_m ** (-2 / 3) * Iw
    return c - s

if __name__ == '__main__':
    for lm in [1e-6, 1e-4, 1e-2, 0.05, 0.125]:
        print('lam_m=%g  D_B=%.6f  (head 2.75 lam^-1/2 = %.4f)  D_V=%.6f' % (lm, D(lm, ebar, IB), -(-1.4603545) * (4 * sqrt(2) / 3) * lm ** -0.5, D(lm, pedge_fast, I)))
    # kappa_B, kappa_V: substitute lam = u^6 (integrand ~ lam^-5/6 at 0 -> u^0)
    CH = 1.0541  # D_B ~ CH lam^-1/2 at 0 (CE * (-zeta(1/2)/zeta(3/2)) = 1.8856 * 0.5590)
    print('CE*(-zeta(1/2)/zeta(3/2)) =', (4*sqrt(2)/3)*1.4603545/2.6123753)
    def kap(f, Iw, top, lo=1e-8, head=True):
        g = lambda u: 6 * u ** 3 * D(u ** 6, f, Iw)
        v = quad(g, lo ** (1 / 6), top ** (1 / 6), epsabs=1e-9, epsrel=1e-9, limit=200)[0]
        if head: v += 6 * CH * lo ** (1 / 6)
        return (2 / 3) * 4 ** (-1 / 3) * v
    for top in [0.125, 0.12, 0.11]:
        print('lam_top=%.3f  kappa_B=%.5f  kappa_V=%.5f' % (top, kap(ebar, IB, top), kap(pedge_fast, I, top, head=False)))
    # the N^(-1/12) piece: missing head below lam_m(smin) = 2/sqrt N
    print('head(lam) = (2/3) 4^(-1/3) 6 CH lam^(1/6) = %.4f lam^(1/6)' % ((2/3)*4**(-1/3)*6*CH))
    for N in [1e9, 1e12, 1e16, 1e20]:
        lo = 2 / sqrt(N)
        print('N=%.0e  lam_m(smin)=%.2e  head to add back = %.4f' % (N, lo, (2/3)*4**(-1/3)*6*CH*lo**(1/6)))
    # check D_B's small-lambda law at 1e-8, 1e-7 with QM = 20000
    for lm in [1e-8, 1e-7, 1e-6]:
        print('lam_m=%g  D_B - CH lam^-1/2 = %.4f   D_V = %.5f' % (lm, D(lm, ebar, IB) - CH*lm**-0.5, D(lm, pedge_fast, I)))
