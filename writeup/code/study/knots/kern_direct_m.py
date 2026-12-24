# Direct dual-square odd kernels for window m (4 or 6), with small-prime restriction S and the finite-cut linear term removed (kern_direct generalised).
import math, numpy as np; from sympy import mobius
def make(MEXP):
    X = np.linspace(0, 16, 32001); dX = X[1] - X[0]; PhiX = X**MEXP * np.exp(-X * X / 2); F0 = {4: 3, 6: 15}[MEXP] * math.sqrt(2 * math.pi)
    ETA = np.linspace(0, 6.0, 12001); Phis = np.array([2 * dX * (PhiX * np.sin(2 * math.pi * e * X)).sum() for e in ETA])
    phis = lambda e: np.interp(np.minimum(e, 6.0), ETA, Phis) * (e < 6.0)
    Y = np.linspace(0, 6, 60001); G0 = 2 * (Y[1] - Y[0]) * phis(Y * Y).sum()
    def kodd(J, S=(), odd_j=False, A=401):
        tot = 0.0; RA = 0.0; dens = (0.5 if odd_j else 1.0)
        for s in S: dens *= 1 - 1 / s
        for a in range(1, A + 1, 2):
            mu = int(mobius(a))
            if mu == 0 or any(a % s == 0 for s in S): continue
            RA += mu / a; jmax = int(3 * a * J) + 2; j = np.arange(1, jmax + 1)
            if odd_j: j = j[j % 2 == 1]
            for s in S: j = j[j % s != 0]
            tot += mu / a**2 * phis(j * j / (a * a * J * J)).sum()
        return -math.pi**2 / (4 * F0) * (tot - J * dens * G0 / 2 * RA)
    JG = np.exp(np.linspace(math.log(0.05), math.log(60), 160))
    def build_odd(S=()):
        ko = np.array([kodd(j, S) for j in JG]); ko4 = np.array([kodd(2 * j, S, odd_j=True) for j in JG])
        itp = lambda tab: (lambda J: np.interp(np.log(np.clip(np.atleast_1d(J).astype(float), JG[0], JG[-1])), np.log(JG), tab))
        return dict(Ko=itp(ko), Ko4=itp(ko4))
    return build_odd, kodd, F0, G0
