"""Loop 27: assemble the remainder of the Z law from the derived correlation profile.
Kernel shortfall (theory_sq - exact, in units W^2/N) at u = 1.2, 1.3, 1.4:  P = 397: .092 .036 .011;  P = 1997: .040 .010 .001;  P = 9973: .040 .010 .008.
Model: the non-square frequencies enter as  Rem = sum_a mu(a) (M / 2a^2) sum_{l ns} E(l) <Phihat(l M / (a^2 D))>_pairs,
   <.>_pairs = sum_{p != p'} (pp')^{-1/2} (.) / W^2  (the excess spread over the pairs by their weight),
   E(l) = R(l) - R_dual(l): the part of the correlations NOT already in the square-frequency kernel K.  Two versions:
   A: E from the measured R(l) minus the pointwise dual formula (differences of the cumulative dual prediction);
   B: E(l) = Sbar(l)^2 with Sbar the bin mean of S_l (the Chebyshev mean shift), the smooth model.
Output: predicted shortfall = -Rem / (Den W^2/N) for each u, next to the observed shortfall.
"""
import math, sys, numpy as np
sys.argv = ['x']; exec(open('cfunc.py').read().split("print('G(z):'")[0])   # G(z)
P0 = int(__import__('os').environ.get('EXP', 2000)); LMAX = 400000
observed = {1997: {1.2: .040, 1.3: .010, 1.4: .001}, 9973: {1.2: .040, 1.3: .010, 1.4: .008}, 397: {1.2: .092, 1.3: .036, 1.4: .011}}
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0]; Q = pr[(pr % 4 == 1) & (pr >= 5)].astype(float); N = len(Q); P = int(Q[-1])
w = Q ** -0.5; W2 = w.sum()**2 - (w * w).sum(); sigma = (1 / Q).sum()
ls = np.arange(LMAX + 1); S = np.zeros(LMAX + 1); sig = np.zeros(LMAX + 1)
for q in Q:
    q = int(q); t = np.full(q, -1, dtype=np.int8); t[0] = 0; t[(np.arange(1, (q + 1) // 2) ** 2) % q] = 1
    v = t[ls % q]; S += v * q ** -0.5; sig += (v != 0) / q
R = S * S - sig
ns = np.ones(LMAX + 1, dtype=bool); ns[0] = False; ns[np.arange(1, int(math.isqrt(LMAX)) + 1) ** 2] = False
iu = np.triu_indices(N, 1); D = (Q[:, None] * Q[None, :])[iu]; wD = 2 * (w[:, None] * w[None, :])[iu]
# dual cumulative prediction for sum_{l <= X, ns} R(l), at every X (coarse grid then interpolate)
Xg = np.unique(np.concatenate([np.arange(1, 2000), np.exp(np.linspace(math.log(2000), math.log(LMAX), 400)).astype(int)]))
cumdual = np.array([math.sqrt(X) * ((wD * G(X / D)).sum() - (W2 - sigma)) for X in Xg])
cum_meas = np.cumsum(np.where(ns, R, 0.0))
E_A = np.zeros(LMAX + 1)   # version A: pointwise excess as derivative of (measured - dual) cumulative
cd_full = np.interp(ls, Xg, cumdual)
exc = cum_meas - cd_full
E_A[1:] = np.diff(exc); E_A[~ns] = 0.0
# version B: Sbar(l)^2 from log bins of the measured S_l over non-squares
E_B = np.zeros(LMAX + 1)
edges = np.unique(np.concatenate([[2, 4, 8, 16, 32, 64, 128, 256, 512], np.exp(np.linspace(math.log(512), math.log(LMAX + 1), 60)).astype(int)]))
for a, b in zip(edges[:-1], edges[1:]):
    m = ns[a:b]
    if m.sum() == 0: continue
    E_B[a:b][m] = S[a:b][m].mean() ** 2
def phihat(y):
    z = 2 * math.pi * y; out = np.zeros_like(z); m = z < 8
    out[m] = math.sqrt(2 * math.pi) * np.exp(-z[m]**2 / 2) * (z[m]**4 - 6 * z[m]**2 + 3); return out
INTPHI = 3 * math.sqrt(math.pi / 2)
from sympy import mobius
print('P = %d, N = %d, W^2/N = %.4f; shortfall model vs observed (kernel units):' % (P, N, W2 / N))
print('%5s %12s %12s %10s' % ('u', 'model A', 'model B', 'observed'))
for u in (1.2, 1.3, 1.4):
    M = P ** u; Den = N * 4 / math.pi**2 * M * INTPHI
    remA = remB = 0.0
    for a in range(1, 200, 2):
        mu = int(mobius(a))
        if mu == 0: continue
        lmax = int(1.2 * a * a * D.max() / M) + 2
        if lmax > LMAX: lmax = LMAX
        l = ls[1:lmax + 1]
        # pair-averaged weight <Phihat(l M / (a^2 D))>, computed on a log grid in l for speed
        lg = np.unique(np.concatenate([np.arange(1, min(lmax, 300) + 1), np.exp(np.linspace(math.log(300), math.log(lmax + 1), 200)).astype(int)]))
        lg = lg[lg <= lmax]
        wt = np.array([(wD * phihat(x * M / (a * a * D))).sum() / W2 for x in lg])
        wfull = np.interp(l, lg, wt)
        remA += mu * (M / (2 * a * a)) * (E_A[1:lmax + 1] * wfull).sum()
        remB += mu * (M / (2 * a * a)) * (E_B[1:lmax + 1] * wfull).sum()
    print('%5.2f %+12.4f %+12.4f %10.3f' % (u, -remA / Den / (W2 / N), -remB / Den / (W2 / N), observed[P][u]))
