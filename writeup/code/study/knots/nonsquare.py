"""Loop 22: the non-square-frequency part of the Z-twin law, frequency by frequency (a = 1 term), at P = 1997.
C(l) = (M/2) sum_{p != p'} (pp')^{-1/2} (l/pp') Phihat(l M / (pp'))  for l <= L;  squares vs non-squares;
kernel units: divide by Den * (W^2/N) ... we report delta g = C/Den with Den = N (4/pi^2) M int Phi, and the cumulative non-square sum in l.
Also R(l) = S_l^2 - sum_{p not | l} 1/p with S_l = sum_p (l/p) p^{-1/2}, and the model S_l ~ (1/2)(ln L(1/2, chi_l) + ln L(1/2, chi_{-4l})) + const (PARI lfun).
"""
import math, sys, numpy as np
P0 = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
us = [float(a) for a in sys.argv[2:]] or [1.2, 1.3, 1.4]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0]; Q = pr[(pr % 4 == 1) & (pr >= 5)]; N = len(Q); P = int(Q[-1]); Qf = Q.astype(float)
w = Qf ** -0.5; W2 = w.sum()**2 - (w * w).sum()
INTPHI = 3 * math.sqrt(math.pi / 2)
def phihat(y):
    z = 2 * math.pi * y; out = np.zeros_like(z); m = z < 8
    out[m] = math.sqrt(2 * math.pi) * np.exp(-z[m]**2 / 2) * (z[m]**4 - 6 * z[m]**2 + 3); return out
chi = {}
for q in Q:
    q = int(q); t = np.full(q, -1, dtype=np.int8); t[0] = 0; t[(np.arange(1, (q + 1) // 2) ** 2) % q] = 1; chi[q] = t
print('P = %d, N = %d, W^2/N = %.4f' % (P, N, W2 / N))
iu = np.triu_indices(N, 1); D = (Qf[:, None] * Qf[None, :])[iu]; wD = (w[:, None] * w[None, :])[iu]
for u in us:
    M = P ** u; Den = N * 4 / math.pi**2 * M * INTPHI
    L = int(1.2 * P * P / M) + 2
    X = np.empty((N, L + 1), dtype=np.int8)
    ls = np.arange(L + 1)
    for i, q in enumerate(Q): X[i] = chi[int(q)][ls % int(q)]
    Xf = X.astype(np.float32)
    C = np.zeros(L + 1)
    for l in range(1, L + 1):
        chiD = (Xf[:, l][:, None] * Xf[:, l][None, :])[iu]
        C[l] = M * (wD * chiD * phihat(l * M / D)).sum()      # both orderings p != p' -> factor 2 cancels the 1/2
    issq = np.zeros(L + 1, dtype=bool); issq[np.arange(1, int(math.sqrt(L)) + 1) ** 2] = True
    sq = C[issq].sum() / Den; ns = C[~issq].sum() / Den
    print('\nu = %.2f, M = %.0f, J = %.2f, L = %d:  a = 1 term:  squares -> delta g = %.5f (kernel %.4f), non-squares -> delta g = %+.5f (kernel %+.4f)' % (u, M, P ** (1 - u / 2), L, sq, -sq / (W2 / N), ns, -ns / (W2 / N)))
    cum = np.cumsum(np.where(issq, 0.0, C)) / Den
    for X_ in (4, 10, 20, 50, 100, 200, L): print('   cumulative non-square to l <= %4d: delta g = %+.5f' % (X_, cum[min(X_, L)]))
    top = np.argsort(-np.abs(np.where(issq, 0, C)))[:12]
    print('   largest |C(l)| non-square:', ', '.join('l=%d: %+.5f' % (l, C[l] / Den) for l in top))
    if u == us[0]:
        S = (Xf.astype(float) * w[:, None]).sum(0); sig = (((X != 0) * (1 / Qf)[:, None])).sum(0); R = S * S - sig
        np.save('nonsquare_R.npy', np.vstack([ls, S, sig, R]))
        print('   R(l) = S_l^2 - sum 1/p for l = 2..30:', ', '.join('%d:%+.2f' % (l, R[l]) for l in range(2, 31)))
