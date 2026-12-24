# Kernel for a character whose conductor contains a SMALL prime p0 (triples D' = p0 p p'): the dual squares j must be coprime to D', so
#   sum_{p0 not | j} F(j h) = sum_j F(j h) - sum_j F(p0 j h): the boundary constant -F(0)/2 (the kernel's "1") cancels once p0 h << 1, i.e. J >> p0.
#   K1^{(p0)}(J) = K1(J) - K1(J/p0), Möbius indices restricted to p0 not | a.  Same subtraction applied to K_mix and K_odd (both -> 0 at large J anyway).
import math, numpy as np; from sympy import mobius; from scipy.integrate import quad
HE = {4: lambda z: z**4 - 6 * z**2 + 3, 6: lambda z: -z**6 + 15 * z**4 - 45 * z**2 + 15}
def build_p0(MEXP, p0, AMAX=201, restrict_a=True):
    X = np.linspace(0, 14, 28001); dX = X[1] - X[0]; PhiX = X**MEXP * np.exp(-X * X / 2)
    def Fcf(y):
        z = 2 * math.pi * np.asarray(y, float) ** 2; return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * HE[MEXP](z)
    F0 = float(Fcf(0.0)); FH0 = 2 * quad(lambda y: float(Fcf(y)), 0, 3, limit=400)[0]
    Y = np.linspace(0, math.sqrt(3.0), 6001); dY = Y[1] - Y[0]; g = np.empty_like(Y)
    for i0 in range(0, len(Y), 200):
        yy = Y[i0:i0 + 200, None] ** 2; g[i0:i0 + 200] = 2 * dX * (PhiX[None, :] * np.sin(2 * math.pi * yy * X[None, :])).sum(axis=1)
    XI = np.exp(np.linspace(math.log(0.01), math.log(200), 2500)); ghat = np.array([2 * dY * (g * np.cos(2 * math.pi * xi * Y)).sum() for xi in XI])
    gh = lambda xi: np.interp(xi, XI, ghat, right=0.0)
    MU = [(a, int(mobius(a))) for a in range(1, AMAX + 1, 2) if mobius(a) != 0 and (not restrict_a or a % p0 != 0)]
    NN = np.arange(-4000, 4001, dtype=float); SF = lambda h: Fcf(NN * h).sum()
    K1s = lambda j: 1 - (SF(1 / j) - j * FH0) / F0
    k1m = lambda j: -(1 / F0) * (SF(1 / (2 * j)) - SF(1 / j) - j * FH0)
    ms = np.arange(1, 80); k1o = lambda j: -(math.pi**2 / (4 * F0)) * j * gh(ms * j).sum()   # per-a odd piece (mu/a weight applied below)
    JG = np.exp(np.linspace(math.log(1e-3), math.log(400), 800)); Ks = np.zeros_like(JG); Km = np.zeros_like(JG); Ko = np.zeros_like(JG)
    for a, mu in MU:
        Ks += mu / a**2 * np.array([K1s(a * j) - K1s(a * j / p0) for j in JG]); Km += mu / a**2 * np.array([k1m(a * j) - k1m(a * j / p0) for j in JG])
        Ko += mu / a * np.array([k1o(a * j) - k1o(a * j / p0) for j in JG])
    Ks *= math.pi**2 / 8; Km *= math.pi**2 / 8
    itp = lambda tab: (lambda J: np.interp(np.log(np.atleast_1d(J).astype(float)), np.log(JG), tab, left=tab[0], right=tab[-1]))
    return dict(Ks=itp(Ks), Km=itp(Km), Ko=itp(Ko))
