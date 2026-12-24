# Kernels for a conductor containing a SET S of small primes (all of them restrict the Möbius indices and the dual squares).
#   even kernels (Poisson shortcut valid): K1^{(S)}(J) = sum_{d | rad S} mu(d) K1(J/d), Möbius indices (a, S) = 1   [K_same, K_mix]
#   odd kernels: direct dual-square sums with (a, S) = (j, S) = 1 (kern_direct)                                   [K_odd, K_odd4]
import math, numpy as np; from sympy import mobius, divisors
from kern_direct import kodd_direct, JG as JGo
from kern_p0 import HE
from scipy.integrate import quad
_cache = {}
def build_S(S, MEXP=4, AMAX=201):
    S = tuple(sorted(set(S)))
    if S in _cache: return _cache[S]
    def Fcf(y):
        z = 2 * math.pi * np.asarray(y, float) ** 2; return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * HE[MEXP](z)
    F0 = float(Fcf(0.0)); FH0 = 2 * quad(lambda y: float(Fcf(y)), 0, 3, limit=400)[0]
    NN = np.arange(-4000, 4001, dtype=float); SF = lambda h: Fcf(NN * h).sum()
    K1s = lambda j: 1 - (SF(1 / j) - j * FH0) / F0
    k1m = lambda j: -(1 / F0) * (SF(1 / (2 * j)) - SF(1 / j) - j * FH0)
    rad = 1
    for s in S: rad *= s
    dv = [(d, int(mobius(d))) for d in divisors(rad)]
    MU = [(a, int(mobius(a))) for a in range(1, AMAX + 1, 2) if mobius(a) != 0 and all(a % s for s in S)]
    JG = np.exp(np.linspace(math.log(1e-3), math.log(400), 300)); Ks = np.zeros_like(JG); Km = np.zeros_like(JG)
    for a, mu in MU:
        Ks += mu / a**2 * np.array([sum(md * K1s(a * j / d) for d, md in dv) for j in JG]); Km += mu / a**2 * np.array([sum(md * k1m(a * j / d) for d, md in dv) for j in JG])
    Ks *= math.pi**2 / 8; Km *= math.pi**2 / 8
    ko = np.array([kodd_direct(j, S) for j in JGo]); ko4 = np.array([kodd_direct(2 * j, S, odd_j=True) for j in JGo])
    itp = lambda grid, tab: (lambda J: np.interp(np.log(np.clip(np.atleast_1d(J).astype(float), grid[0], grid[-1])), np.log(grid), tab))
    out = dict(Ks=itp(JG, Ks), Km=itp(JG, Km), Ko=itp(JGo, ko), Ko4=itp(JGo, ko4)); _cache[S] = out; return out
