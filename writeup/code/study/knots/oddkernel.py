# Odd-character dual-square kernel (KNOTS 9o): for a mixed pair D = pp' (p = 1, p' = 3 mod 4) the Jacobi symbol (pp'/k) is the ODD primitive
# character chi_{-D}.  One-sided Poisson with the sine transform Phi_s(eta) = 2 int_0^inf Phi(x) sin(2 pi eta x) dx gives, after the odd-b
# refund (half) and the j-Poisson with g(y) = Phi_s(y^2), g(0) = 0:
#   E_k[(pp'/k)]  (all odd squarefree k)  = -(1/sqrt D) K_odd(J),  K_odd(J) = -(pi^2/(4 F0)) J sum_{a odd sqfree} mu(a)/a sum_{m>=1} ghat(m a J),  J = sqrt(D/M).
# Per residue class of k mod 4:  class 1: -(1/sqrt D)[K_odd + K_mix],  class 3: -(1/sqrt D)[K_odd - K_mix],  K_mix = the even kernel of mixk.py (x1).
import sys, math, numpy as np; from sympy import mobius
F0 = 3 * math.sqrt(2 * math.pi)
X = np.linspace(0, 12, 24001); dX = X[1] - X[0]; PhiX = X**4 * np.exp(-X * X / 2)
ETA = np.linspace(0, 3.0, 3001)
Phis = np.array([2 * dX * (PhiX * np.sin(2 * math.pi * e * X)).sum() for e in ETA])
Y = np.linspace(0, math.sqrt(3.0), 6001); dY = Y[1] - Y[0]; g = np.interp(Y * Y, ETA, Phis)
XI = np.exp(np.linspace(math.log(0.01), math.log(60), 1500)); ghat = np.array([2 * dY * (g * np.cos(2 * math.pi * xi * Y)).sum() for xi in XI])
def gh(xi): return np.interp(xi, XI, ghat, right=0.0)
print('Phi_s(0.2) = %.4f, Phi_s(1) = %.4f; ghat(0.01) = %.4f, ghat(1) = %.4f, ghat(3) = %.5f' % (np.interp(0.2, ETA, Phis), np.interp(1, ETA, Phis), gh(0.01), gh(1.0), gh(3.0)))
AM = 201; MU = [(a, int(mobius(a))) for a in range(1, AM, 2) if mobius(a) != 0]
def K_odd(J):
    J = np.atleast_1d(J).astype(float); out = np.zeros_like(J)
    for a, mu in MU:
        ms = np.arange(1, 80)
        out += mu / a * np.array([gh(ms * a * j).sum() for j in J])
    return -(math.pi**2 / (4 * F0)) * J * out
# even mixed kernel K_mix (x1) from mixk.py's definition
src = open('zkernel_theory.py').read(); body = src[src.index('# ---- F and its Fourier transform'):src.index('AMAX = 201')]
ns = {'sys': sys, 'math': math, 'np': np, 'mobius': mobius, 'MEXP': 4}; exec(body, ns); Fhat = ns['Fhat']; F0z = ns['F0']
def k1(J):
    J = np.atleast_1d(J).astype(float); out = np.empty_like(J)
    for i, j in enumerate(J):
        ms = np.arange(1, int(40 / j) + 2); out[i] = -(2 / F0z) * 2 * j * (Fhat(2 * ms * j).sum() - 0.5 * Fhat(ms * j).sum())
    return out
def K_mix(J):
    J = np.atleast_1d(J).astype(float); out = np.zeros_like(J)
    for a, mu in MU: out += mu / a**2 * k1(a * J)
    return math.pi**2 / 8 * out
for j in (0.5, 1, 1.5, 2, 3, 5, 8): print('J = %4.1f: K_odd = %+.4f   K_mix = %+.4f' % (j, K_odd(j)[0], K_mix(j)[0]))
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3].astype(float); P = Q[-1]; c1 = Q % 4 == 1; c3 = Q % 4 == 3; w = Q**-0.5
print('P = %d' % P)
for u in us:
    M = P**u; JD = np.sqrt(np.outer(Q[c1], Q[c3]) / M); ww = np.outer(w[c1], w[c3])
    Ko = (ww * K_odd(JD.ravel()).reshape(JD.shape)).sum() * 2; Km = (ww * K_mix(JD.ravel()).reshape(JD.shape)).sum() * 2
    print('u = %.2f: sum K_odd = %+.2f, sum K_mix = %+.2f  ->  cross deficit: pooled %+.2f, class k=1 mod 4 %+.2f, class k=3 mod 4 %+.2f' % (u, Ko, Km, Ko, Ko + Km, Ko - Km), flush=True)
