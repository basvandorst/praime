# Model for the u-dependent excess (kernel minus exact, kernel units), KNOTS 9p:
#   Excess(u) = (pi^2 sigma^2 / (4 W^2)) * sum_{a odd sqfree} mu(a)/a^2 * W^-2 sum_{p != p'} (pp')^{-1/2} E(M/(a^2 pp')),   E(c) = -2 sum_{l>=1} Phihat(l c)/Phihat(0),
# from: mean of R(l) over small nonsquare l = -sigma^2 (9d plateau), Euler-Maclaurin boundary of the low dual frequencies.  No fitted constant.
import sys, math, numpy as np; from sympy import mobius
def phihat(y):
    z = 2 * math.pi * np.asarray(y, float); return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z**4 - 6 * z**2 + 3)
PH0 = 3 * math.sqrt(2 * math.pi)
CG = np.exp(np.linspace(math.log(1e-4), math.log(50), 2000))
EG = np.array([-2 * phihat(np.arange(1, int(3 / c) + 2) * c).sum() / PH0 for c in CG])
def E(c): return np.interp(np.log(np.clip(c, 1e-4, 50)), np.log(CG), EG)
print('E(c): c = 0.001: %.3f, 0.01: %.3f, 0.05: %.3f, 0.1: %.3f, 0.2: %.3f, 0.5: %.3f, 1: %.3f' % tuple(E(c) for c in (0.001, 0.01, 0.05, 0.1, 0.2, 0.5, 1)))
MU = [(a, int(mobius(a))) for a in range(1, 400, 2) if mobius(a) != 0]
obs = {397: {1.1: .118, 1.2: .092, 1.3: .036, 1.4: .011, 1.5: -.002}, 1997: {1.2: .040, 1.3: .010, 1.4: .001, 1.5: .008}, 9973: {1.2: .040, 1.3: .010, 1.4: .008, 1.5: .002}}
for P0 in (400, 2000, 10000):
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1].astype(float); P = int(Q[-1]); w = Q**-0.5
    W2 = w.sum()**2 - (w * w).sum(); sig = (1 / Q).sum(); ww = np.outer(w, w); np.fill_diagonal(ww, 0.0); PP = np.outer(Q, Q)
    print('P = %d: sigma = %.4f, W^2 = %.3f, prefactor pi^2 sigma^2/(4 W^2) = %.4f' % (P, sig, W2, math.pi**2 * sig**2 / (4 * W2)))
    for u in (1.1, 1.2, 1.3, 1.4, 1.5):
        M = P ** u; tot = 0.0
        for a, mu in MU:
            tot += mu / a**2 * (ww * E(M / (a * a * PP))).sum() / W2
        ex = math.pi**2 * sig**2 / (4 * W2) * tot
        print('   u = %.1f: Excess_pred = %+.4f   observed (kernel - exact) = %s' % (u, ex, obs.get(P, {}).get(u, 'n/a')), flush=True)
