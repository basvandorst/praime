# Direct dual-square odd kernels with small-prime restrictions (the j-Poisson shortcut fails when the Möbius sum is restricted):
#   K_odd^{(S)}(J)  = -(pi^2/(4 F0)) sum_{a odd sqfree, (a,S)=1} mu(a)/a^2 sum_{j>=1, (j,S)=1} Phi_s(j^2/(a^2 J^2))      [mixed type, conductor D]
#   K_odd4^{(S)}(J) = -(pi^2/(4 F0)) sum_{a odd sqfree, (a,S)=1} mu(a)/a^2 sum_{j odd, (j,S)=1} Phi_s(j^2/(a^2 (2J)^2))  [same type, conductor 4D]
# Sign convention as kern_m (class split (c1 - c3)/2 of sqrt(D) E = -K).  Tabulated on a J grid.
import math, numpy as np; from sympy import mobius
X = np.linspace(0, 14, 28001); dX = X[1] - X[0]; PhiX = X**4 * np.exp(-X * X / 2); F0 = 3 * math.sqrt(2 * math.pi)
ETA = np.linspace(0, 6.0, 12001); Phis = np.array([2 * dX * (PhiX * np.sin(2 * math.pi * e * X)).sum() for e in ETA])
def phis(e): return np.interp(np.minimum(e, 6.0), ETA, Phis) * (e < 6.0)
_Y = np.linspace(0, 6, 60001); G0 = 2 * (_Y[1] - _Y[0]) * phis(_Y * _Y).sum()     # int_{-inf}^{inf} Phi_s(y^2) dy = 2.6947
def kodd_direct(J, S=(), odd_j=False, A=401):
    # The finite Möbius cut leaves a spurious linear term J * dens * G0/2 * sum_{a<=A} mu(a)/a (the true sum is 0); it is removed analytically (loop 62).
    tot = 0.0; RA = 0.0; dens = (0.5 if odd_j else 1.0)
    for s in S: dens *= 1 - 1 / s
    for a in range(1, A + 1, 2):
        mu = int(mobius(a))
        if mu == 0 or any(a % s == 0 for s in S): continue
        RA += mu / a
        jmax = int(3 * a * J) + 2; j = np.arange(1, jmax + 1)
        if odd_j: j = j[j % 2 == 1]
        for s in S: j = j[j % s != 0]
        tot += mu / a**2 * phis(j * j / (a * a * J * J)).sum()
    return -math.pi**2 / (4 * F0) * (tot - J * dens * G0 / 2 * RA)
JG = np.exp(np.linspace(math.log(0.05), math.log(60), 160))
def build_odd(S=()):
    ko = np.array([kodd_direct(j, S) for j in JG]); ko4 = np.array([kodd_direct(2 * j, S, odd_j=True) for j in JG])
    itp = lambda tab: (lambda J: np.interp(np.log(np.clip(np.atleast_1d(J).astype(float), JG[0], JG[-1])), np.log(JG), tab))
    return dict(Ko=itp(ko), Ko4=itp(ko4))
