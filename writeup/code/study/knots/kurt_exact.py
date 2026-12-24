# Exact moments of S_k = sum_{p = 1 mod 4, p <= P} (p/k) over odd squarefree k <= 7.5 M, weight Phi(k/M) = (k/M)^4 exp(-(k/M)^2/2), M = P^u.
import sys, math, numpy as np
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1]; N = len(Q); P = int(Q[-1])
tabs = []
for p in Q:
    t = -np.ones(p, dtype=np.int8); t[0] = 0; r = (np.arange(1, p) ** 2) % p; t[r] = 1; tabs.append(t)   # (r/p) = (p/r) for p = 1 mod 4
print('P = %d, N = %d, sum a_p = %.4f' % (P, N, (1 - 1 / (Q + 1.0)).sum()))
for u in us:
    M = P ** u; KMAX = int(7.5 * M) + 1; SEG = 4_000_000
    W = W2 = W4 = WN = 0.0
    for lo in range(1, KMAX + 1, SEG):
        hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
        for d in range(2, int(math.isqrt(hi)) + 1):
            d2 = d * d; start = (-lo) % d2; sq[start::d2] = False
        keep = sq & (k % 2 == 1); k = k[keep]
        S = np.zeros(len(k), dtype=np.int32); Nk = np.zeros(len(k), dtype=np.int32)
        for p, t in zip(Q, tabs):
            v = t[k % p]; S += v; Nk += (v != 0)
        w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); S = S.astype(float)
        W += w.sum(); W2 += (w * S * S).sum(); W4 += (w * S ** 4).sum(); WN += (w * Nk).sum()
    m2 = W2 / W; m4 = W4 / W; k4 = m4 - 3 * m2 * m2
    print('u = %.2f: E[N_k]/E[1] = %.4f, m2 = %.4f (Delta2 = sum a_p - m2 = %.3f; vs E[N_k]: %.3f), m4 = %.2f, kappa4 = %.2f, kappa4/m2^2 = %.4f' % (u, WN / W, m2, (1 - 1 / (Q + 1.0)).sum() - m2, WN / W - m2, m4, k4, k4 / m2**2), flush=True)
