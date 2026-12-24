"""First-regime excess: Delta(X) = <R>_meas(X) - <R>_dual(X) against the cumulative squared mean shift Sbar(X)^2 and the cumulative Var deficit."""
import math, sys, numpy as np
sys.argv = ['x']; exec(open('cfunc.py').read().split("print('G(z):'")[0])   # G
P0 = int(__import__('os').environ.get('EXP', 2000)); LMAX = 400000
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0]; Q = pr[(pr % 4 == 1) & (pr >= 5)].astype(float); N = len(Q); P = int(Q[-1])
w = Q ** -0.5; W2 = w.sum()**2 - (w * w).sum(); sigma = (1 / Q).sum()
ls = np.arange(LMAX + 1); S = np.zeros(LMAX + 1); sig = np.zeros(LMAX + 1)
for q in Q:
    q = int(q); t = np.full(q, -1, dtype=np.int8); t[0] = 0; t[(np.arange(1, (q + 1) // 2) ** 2) % q] = 1
    v = t[ls % q]; S += v * q ** -0.5; sig += (v != 0) / q
ok = np.ones(LMAX + 1, dtype=bool); ok[0] = False; ok[np.arange(1, int(math.isqrt(LMAX)) + 1) ** 2] = False
iu = np.triu_indices(N, 1); D = (Q[:, None] * Q[None, :])[iu]; wD = 2 * (w[:, None] * w[None, :])[iu]
print('P = %d, sigma = %.4f, sigma^2 = %.4f' % (P, sigma, sigma**2))
print('%7s %9s %9s %8s %9s %9s %9s' % ('X', '<R>meas', '<R>dual', 'Delta', 'Sbar^2', 'Var(S)', 'sigma-sig_l'))
for X in (10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000, 400000):
    m = ok[:X + 1]; Sv = S[:X + 1][m]; Rv = (S * S - sig)[:X + 1][m]
    C = (wD * G(X / D)).sum() / W2; Rd = math.sqrt(X) * (W2 * (C - 1) + sigma) / (X - math.sqrt(X))
    print('%7d %+9.3f %+9.3f %+8.3f %9.3f %9.3f %9.3f' % (X, Rv.mean(), Rd, Rv.mean() - Rd, Sv.mean()**2, Sv.var(), sigma - sig[:X + 1][m].mean()))
