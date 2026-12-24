# Kernels K_same, K_mix (cosine, Poisson with closed-form F) and K_odd (sine transform, quadrature) for the window Phi_m(x) = x^m e^{-x^2/2}, m = 4 or 6.
import math, numpy as np; from sympy import mobius; from scipy.integrate import quad
HE = {4: lambda z: z**4 - 6 * z**2 + 3, 6: lambda z: -z**6 + 15 * z**4 - 45 * z**2 + 15}
def build(MEXP, AMAX=201):
    X = np.linspace(0, 14, 28001); dX = X[1] - X[0]; PhiX = X**MEXP * np.exp(-X * X / 2)
    def Fcf(y):
        z = 2 * math.pi * np.asarray(y, float) ** 2; return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * HE[MEXP](z)
    F0 = float(Fcf(0.0)); FH0 = 2 * quad(lambda y: float(Fcf(y)), 0, 3, limit=400)[0]
    Y = np.linspace(0, math.sqrt(3.0), 6001); dY = Y[1] - Y[0]; g = np.empty_like(Y)
    for i0 in range(0, len(Y), 200):
        yy = Y[i0:i0 + 200, None] ** 2; g[i0:i0 + 200] = 2 * dX * (PhiX[None, :] * np.sin(2 * math.pi * yy * X[None, :])).sum(axis=1)
    XI = np.exp(np.linspace(math.log(0.01), math.log(200), 2500)); ghat = np.array([2 * dY * (g * np.cos(2 * math.pi * xi * Y)).sum() for xi in XI])
    gh = lambda xi: np.interp(xi, XI, ghat, right=0.0)
    MU = [(a, int(mobius(a))) for a in range(1, AMAX + 1, 2) if mobius(a) != 0]
    NN = np.arange(-4000, 4001, dtype=float); SF = lambda h: Fcf(NN * h).sum()
    # for j > 500 the n-sum (|n| <= 4000) would be truncated; there K1s = 1 and k1m = 0 to better than 1e-10 (Euler-Maclaurin, all odd derivatives of F vanish at 0)
    K1s = lambda j: 1.0 if j > 500 else 1 - (SF(1 / j) - j * FH0) / F0
    k1m = lambda j: 0.0 if j > 500 else -(1 / F0) * (SF(1 / (2 * j)) - SF(1 / j) - j * FH0)
    JG = np.exp(np.linspace(math.log(1e-3), math.log(400), 800)); Ks = np.zeros_like(JG); Km = np.zeros_like(JG); Ko = np.zeros_like(JG); ms = np.arange(1, 80)
    for a, mu in MU:
        Ks += mu / a**2 * np.array([K1s(a * j) for j in JG]); Km += mu / a**2 * np.array([k1m(a * j) for j in JG])
        Ko += mu / a * np.array([gh(ms * a * j).sum() for j in JG])
    Ks *= math.pi**2 / 8; Km *= math.pi**2 / 8; Ko *= -(math.pi**2 / (4 * F0)) * JG
    itp = lambda tab: (lambda J: np.interp(np.log(np.atleast_1d(J).astype(float)), np.log(JG), tab, left=tab[0], right=tab[-1]))
    return dict(F0=F0, FH0=FH0, Ks=itp(Ks), Km=itp(Km), Ko=itp(Ko))
