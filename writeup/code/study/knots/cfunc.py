"""Loop 25: the second regime of <R>_X in closed form.
T(X) := sum_{p != p'} (pp')^{-1/2} sum_{l <= X} chi_{pp'}(l).  Polya-Vinogradov (chi even, Gauss sum sqrt D):
   sum_{l <= X} chi_D(l) = (sqrt D / pi) sum_{m >= 1} chi_D(m) sin(2 pi m X / D) / m.
Keeping the square frequencies m = j^2 (the non-squares average out over the pairs to first order):
   sum_{l <= X} chi_D(l) ~ sqrt X * G(X/D),   G(z) = (1 / (pi sqrt z)) sum_j sin(2 pi j^2 z) / j^2,   G(0) = 1, G(z) ~ z^{-1/2} for z >> 1.
So T(X) ~ sqrt X W^2 C(X),  C(X) = (1/W^2) sum_{p != p'} (pp')^{-1/2} G(X/pp'),  and for the non-square mean
   <R>_X^{ns} = [T(X) - sqrt X (W^2 - sigma)] / (X - sqrt X)  ~  sqrt X [W^2 (C(X) - 1) + sigma] / (X - sqrt X).
Compare with the measured cumulative <R>_X (rprofile logs) at P = 1997 and 9973.  No fitted constant.
"""
import math, numpy as np, sys
def G(z):
    z = np.atleast_1d(z).astype(float); out = np.empty_like(z)
    for i, zz in enumerate(z):
        if zz < 1e-9: out[i] = 1.0; continue
        J = int(60 / math.sqrt(zz)) + 200
        j = np.arange(1, J + 1)
        # smooth the tail of the conditionally convergent sum with a mild damping to avoid cutoff ringing
        out[i] = (np.sin(2 * math.pi * j * j * zz) / j**2 * np.exp(-(j / J)**2 * 4)).sum() / (math.pi * math.sqrt(zz))
    return out
print('G(z):', ', '.join('G(%g) = %.4f' % (z, G(z)[0]) for z in (0.001, 0.01, 0.1, 0.3, 1, 3, 10)))
measured = {1997: {10: +0.095, 30: -0.155, 100: -0.307, 300: -0.345, 1e3: -0.362, 3e3: -0.326, 1e4: -0.254, 3e4: -0.189, 1e5: -0.128, 4e5: -0.075},
            9973: {10: +0.043, 30: -0.199, 100: -0.338, 300: -0.389, 1e3: -0.440, 3e3: -0.438, 1e4: -0.395, 3e4: -0.329, 1e5: -0.251, 4e5: -0.172}}
PS = [int(a) for a in sys.argv[1:]] or [2000, 10000]
for P0 in PS:
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    pr = np.nonzero(s)[0]; Q = pr[(pr % 4 == 1) & (pr >= 5)].astype(float); N = len(Q); P = int(Q[-1])
    w = Q ** -0.5; W2 = w.sum()**2 - (w * w).sum(); sigma = (1 / Q).sum()
    iu = np.triu_indices(N, 1); D = (Q[:, None] * Q[None, :])[iu]; wD = 2 * (w[:, None] * w[None, :])[iu]
    print('\nP = %d, N = %d, W^2 = %.2f, sigma = %.4f' % (P, N, W2, sigma))
    print('%8s %8s %10s %10s %10s' % ('X', 'C(X)', '<R>_pred', '<R>_meas', 'diff'))
    for X in (1e3, 3e3, 1e4, 3e4, 1e5, 4e5):
        Rm = measured.get(P, {}).get(X, float('nan'))
        C = (wD * G(X / D)).sum() / W2
        Rp = math.sqrt(X) * (W2 * (C - 1) + sigma) / (X - math.sqrt(X))
        print('%8.0f %8.4f %+10.3f %+10.3f %+10.3f' % (X, C, Rp, Rm, Rp - Rm))
