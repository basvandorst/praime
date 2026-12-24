# Registered prediction (KNOTS 9o universality): per-class (k mod 4) cross deficits and variances with the window m = 6, Phi(x) = x^6 e^{-x^2/2},
# all odd primes p <= P, u in argv.  Both kernels rebuilt for m = 6 (F(y) = Phihat_6(y^2); Phi_s the sine transform of Phi_6).
import sys, math, numpy as np; from sympy import mobius
MEXP = 6
X = np.linspace(0, 14, 28001); dX = X[1] - X[0]; PhiX = X**MEXP * np.exp(-X * X / 2)
ETA = np.linspace(0, 3.0, 3001)
Phis = np.array([2 * dX * (PhiX * np.sin(2 * math.pi * e * X)).sum() for e in ETA])      # sine transform
Phic = np.array([2 * dX * (PhiX * np.cos(2 * math.pi * e * X)).sum() for e in ETA])      # cosine transform = Phihat
F0 = Phic[0]
Y = np.linspace(0, math.sqrt(3.0), 6001); dY = Y[1] - Y[0]
g = np.interp(Y * Y, ETA, Phis); f = np.interp(Y * Y, ETA, Phic)                            # g(y) = Phi_s(y^2), F(y) = Phihat(y^2)
XI = np.exp(np.linspace(math.log(0.01), math.log(60), 1500))
ghat = np.array([2 * dY * (g * np.cos(2 * math.pi * xi * Y)).sum() for xi in XI]); fhat = np.array([2 * dY * (f * np.cos(2 * math.pi * xi * Y)).sum() for xi in XI])
def gh(xi): return np.interp(xi, XI, ghat, right=0.0)
def fh(xi): return np.interp(xi, XI, fhat, right=0.0)
MU = [(a, int(mobius(a))) for a in range(1, 201, 2) if mobius(a) != 0]
def K_odd(J):
    J = np.atleast_1d(J).astype(float); out = np.zeros_like(J); ms = np.arange(1, 80)
    for a, mu in MU: out += mu / a * np.array([gh(ms * a * j).sum() for j in J])
    return -(math.pi**2 / (4 * F0)) * J * out
def k1_mix(J):
    J = np.atleast_1d(J).astype(float); out = np.empty_like(J)
    for i, j in enumerate(J):
        ms = np.arange(1, int(40 / j) + 2); out[i] = -(4 * j / F0) * (fh(2 * ms * j).sum() - 0.5 * fh(ms * j).sum())
    return out
def K_mix(J):
    J = np.atleast_1d(J).astype(float); out = np.zeros_like(J)
    for a, mu in MU: out += mu / a**2 * k1_mix(a * J)
    return math.pi**2 / 8 * out
def K1_same(J):
    J = np.atleast_1d(J).astype(float); out = np.empty_like(J)
    for i, j in enumerate(J):
        ms = np.arange(1, int(40 / j) + 2); out[i] = 1 - 2 * j * fh(ms * j).sum() / F0
    return out
def K_same(J):
    J = np.atleast_1d(J).astype(float); out = np.zeros_like(J)
    for a, mu in MU: out += mu / a**2 * K1_same(a * J)
    return math.pi**2 / 8 * out
JG = np.exp(np.linspace(math.log(1e-3), math.log(400), 800)); Ko, Km, Ks = K_odd(JG), K_mix(JG), K_same(JG)
def itp(tab): return lambda J: np.interp(np.log(np.atleast_1d(J).astype(float)), np.log(JG), tab, left=tab[0], right=tab[-1])
Ko_f, Km_f, Ks_f = itp(Ko), itp(Km), itp(Ks)
print('m = 6: F(0) = %.4f; K_same(5) = %.3f (->1), K_mix(1,2,3) = %.3f %.3f %.3f, K_odd(1,2,3) = %.3f %.3f %.3f' % (F0, Ks_f(5.0)[0], *Km_f([1, 2, 3]), *Ko_f([1, 2, 3])))
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3].astype(float); P = Q[-1]; c1 = Q % 4 == 1; c3 = Q % 4 == 3; w = Q**-0.5; sa = (1 - 1 / (Q + 1)).sum()
print('P = %d, N = %d, sum a_p = %.4f' % (P, len(Q), sa))
for u in us:
    M = P**u
    def same(cls):
        Qc = Q[cls]; wc = w[cls]; JD = np.sqrt(np.outer(Qc, Qc) / M); ww = np.outer(wc, wc); np.fill_diagonal(ww, 0.0)
        return (ww * Ks_f(JD.ravel()).reshape(JD.shape)).sum()
    dA, dB = same(c1), same(c3)
    JD = np.sqrt(np.outer(Q[c1], Q[c3]) / M); ww = np.outer(w[c1], w[c3])
    Xm = 2 * (ww * Km_f(JD.ravel()).reshape(JD.shape)).sum(); Xo = 2 * (ww * Ko_f(JD.ravel()).reshape(JD.shape)).sum()
    print('u = %.2f: Delta_A = %.2f, Delta_B = %.2f, sum K_mix = %.2f, sum K_odd = %.2f -> class 1: cross %+.2f, sigma^2 %.2f; class 3: cross %+.2f, sigma^2 %.2f' % (u, dA, dB, Xm, Xo, Xm + Xo, sa - dA - dB - Xm - Xo, Xm - Xo, sa - dA - dB - Xm + Xo), flush=True)
