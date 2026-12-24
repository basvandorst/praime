# Excess model along the 9q derivation path: per pair, sum_{l<=L, ns} chi_D(l) ~ -sqrt(L) G(L/D) (9d completeness), so the non-square dual part of index a is
#   NS_a = -(X_a N(N-1)/Den) * DeltaI(X_a),   DeltaI(X) = -X^{-1/2} int_0^inf Phihat'(s) sqrt(s) [G(s/X) - 1] ds,
# (the G = 1 part is the J Fhat(0) term that cancels over a).  Excess (kernel units) = sum_a mu(a) NS_a * N / W^2 ... both sign conventions printed.
import sys, math, numpy as np; from sympy import mobius
def phihat(y):
    z = 2 * math.pi * np.asarray(y, float); return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z**4 - 6 * z**2 + 3)
def phihat_d(y, h=1e-5): return (phihat(y + h) - phihat(y - h)) / (2 * h)
J = np.arange(1, 200001, dtype=float)
ZG = np.exp(np.linspace(math.log(1e-7), math.log(10.0), 500)); GG = np.empty_like(ZG)
for i, zz in enumerate(ZG):
    damp = np.exp(-(J * J * zz / 400.0)**2)
    GG[i] = (np.sin(2 * math.pi * J * J * zz) / J**2 * damp).sum() / (math.pi * math.sqrt(zz))
def G(z):
    z = np.atleast_1d(z).astype(float)
    return np.where(z < 1e-7, 1.0, np.interp(np.log(np.maximum(z, 1e-7)), np.log(ZG), GG))
print('G(z): ' + ', '.join('z=%g: %.4f' % (z, G(z)[0]) for z in (1e-4, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0)))
S = np.linspace(1e-4, 3.0, 6000); dS = S[1] - S[0]; PHd = phihat_d(S)
F0 = 3 * math.sqrt(2 * math.pi); FH0 = 2.694751
def DeltaI(X):
    return -X**-0.5 * (PHd * np.sqrt(S) * (G(S / X) - 1.0)).sum() * dS
def I_lead(X): return FH0 / (2 * math.sqrt(X))
obs = {397: {1.2: .094, 1.3: .042, 1.4: .012}, 1997: {1.2: .040, 1.3: .010, 1.4: .001}, 9973: {1.2: .040, 1.3: .010, 1.4: .008}}
for P0 in (400, 2000, 10000):
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1].astype(float); N = len(Q); P = Q[-1]; w = Q**-0.5; W2 = w.sum()**2 - (w * w).sum()
    for u in (1.2, 1.3, 1.4):
        M = P**u; Den = N * 4 / math.pi**2 * M * F0 / 2; A = int(math.sqrt(7.5 * M)) + 1
        tot = 0.0; lead = 0.0
        for a in range(1, A + 1, 2):
            mu = int(mobius(a))
            if mu == 0: continue
            X = M / a / a
            tot += mu * (-(X * N * (N - 1) / Den) * DeltaI(X)); lead += mu * (-(X * N * (N - 1) / Den) * I_lead(X))
        print('P = %d, u = %.1f: sum_a mu(a) NS_a (correction part) = %+.5f, (leading J-part, should ~cancel) = %+.5f; in kernel units x N/W^2: %+.4f / %+.4f;  observed excess %.3f' % (P, u, tot, lead, tot * N / W2, lead * N / W2, obs[int(P)][u]), flush=True)
