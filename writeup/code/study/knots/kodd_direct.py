# Direct dual-square form of the odd kernels (no j-Poisson, no dropped linear term):
#   K_odd^{(S)}(J) = (pi^2/(4 F0)) sum_{a odd sqfree, (a,S)=1, a<=A} mu(a)/a^2 sum_{j>=1, (j,S)=1} Phi_s(j^2/(a^2 J^2)),   S = set of small primes in the conductor (none for pairs).
# Compare: pairs K_odd (kern_m, registered): 0.134, 0.225, 0.504, 0.499, 1.05, -0.58 at J = 0.5, 0.7, 1, 1.3, 2, 3; exact triple splits p0 = 3: 0.202, 0.244, 0.362, 0.312, 0.786, -1.040; dual-det p0 = 3: 0.227 (0.5), 0.415 (1), 1.005 (2); p0 = 5: 0.099, 0.219, 0.455, 0.441.
import math, numpy as np; from sympy import mobius; from kern_m import build
X = np.linspace(0, 14, 28001); dX = X[1] - X[0]; PhiX = X**4 * np.exp(-X * X / 2); F0 = 3 * math.sqrt(2 * math.pi)
ETA = np.linspace(0, 6.0, 12001); Phis = np.array([2 * dX * (PhiX * np.sin(2 * math.pi * e * X)).sum() for e in ETA])
def phis(e): return np.interp(np.minimum(e, 6.0), ETA, Phis) * (e < 6.0)
print('Phi_s tail: Phi_s(1) = %.4f, Phi_s(2) = %.5f, Phi_s(4) = %.6f, Phi_s(6) = %.6f' % (phis(1.0), phis(2.0), phis(4.0), phis(5.99)))
K = build(4)
def kodd_direct(J, S=(), A=401):
    tot = 0.0
    for a in range(1, A + 1, 2):
        mu = int(mobius(a))
        if mu == 0 or any(a % s == 0 for s in S): continue
        jmax = int(3 * a * J) + 2; j = np.arange(1, jmax + 1)
        for s in S: j = j[j % s != 0]
        tot += mu / a**2 * phis(j * j / (a * a * J * J)).sum()
    return math.pi**2 / (4 * F0) * tot
for J in (0.5, 0.7, 1.0, 1.3, 2.0, 3.0, 5.0):
    print('J = %.1f: direct pairs %+.4f (kern_m K_odd %+.4f) | direct p0=3 %+.4f | direct p0=5 %+.4f | direct j odd (conductor-4 twist, pairs) %+.4f' % (J, kodd_direct(J), K['Ko'](J)[0], kodd_direct(J, (3,)), kodd_direct(J, (5,)), kodd_direct(J, (2,))), flush=True)
