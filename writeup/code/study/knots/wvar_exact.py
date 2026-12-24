# Exact variance of T_k = sum_{p = 1 mod 4, p <= P} (p/k) p^{-1/2} over odd squarefree k, weight Phi(k/M).
import sys, math, numpy as np
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1]; N = len(Q); P = int(Q[-1])
tabs = []
for p in Q:
    t = -np.ones(p, dtype=np.int8); t[0] = 0; r = (np.arange(1, p) ** 2) % p; t[r] = 1; tabs.append(t)
diag = ((1 - 1 / (Q + 1.0)) / Q).sum()
print('P = %d, N = %d, diag = %.5f' % (P, N, diag))
for u in us:
    M = P ** u; KMAX = int(7.5 * M) + 1; SEG = 4_000_000
    W = W2 = W1 = 0.0; cnt = 0
    for lo in range(1, KMAX + 1, SEG):
        hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
        for d in range(2, int(math.isqrt(hi)) + 1):
            d2 = d * d; sq[(-lo) % d2::d2] = False
        k = k[sq & (k % 2 == 1)]; cnt += len(k)
        T = np.zeros(len(k))
        for p, t in zip(Q, tabs): T += t[k % p] / math.sqrt(p)
        w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
        W += w.sum(); W2 += (w * T * T).sum(); W1 += (w * T).sum()
    print('u = %.2f (%d conductors): E[T^2] = %.5f, E[T] = %.5f, Var = %.5f, E[T^2]/diag = %.5f' % (u, cnt, W2 / W, W1 / W, W2 / W - (W1 / W)**2, W2 / W / diag), flush=True)
