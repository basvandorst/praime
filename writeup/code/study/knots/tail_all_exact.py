# Exact tails of S_k = sum_{all odd p <= P} (p/k) (Jacobi symbol) over odd squarefree k, weight Phi(k/M); thresholds t sigma_pred.
import sys, math, numpy as np
P0 = int(sys.argv[1]); args = sys.argv[2:]; us = [float(args[i]) for i in range(0, len(args), 2)]; sigs = [math.sqrt(float(args[i + 1])) for i in range(0, len(args), 2)]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; N = len(Q); P = int(Q[-1])
tabs = []
for p in Q:
    t = -np.ones(p, dtype=np.int8); t[0] = 0; r = (np.arange(1, p) ** 2) % p; t[r] = 1; tabs.append(t)   # (k/p)
print('P = %d, N = %d' % (P, N))
for u, sig in zip(us, sigs):
    M = P ** u; KMAX = int(7.5 * M) + 1; SEG = 4_000_000
    W = W2 = WA = 0.0; T = np.zeros(3)
    for lo in range(1, KMAX + 1, SEG):
        hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
        for d in range(2, int(math.isqrt(hi)) + 1):
            d2 = d * d; sq[(-lo) % d2::d2] = False
        k = k[sq & (k % 2 == 1)]; ksign = np.where(k % 4 == 1, 1, -1).astype(np.int32)
        S = np.zeros(len(k), dtype=np.int32)
        for p, t in zip(Q, tabs):
            v = t[k % p].astype(np.int32)
            S += v if p % 4 == 1 else v * ksign          # (p/k) = (k/p) * (-1)^{((p-1)/2)((k-1)/2)}
        w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); S = np.abs(S.astype(float))
        W += w.sum(); W2 += (w * S * S).sum(); WA += (w * S).sum()
        for i, tt in enumerate((2, 2.5, 3)): T[i] += w[S > tt * sig].sum()
    print('u = %.2f: sigma^2_exact = %.3f (pred %.3f); fractions |S| > t sigma_pred, t = 2, 2.5, 3: %.5f %.5f %.5f; E|S| = %.3f' % (u, W2 / W, sig * sig, *(T / W), WA / W), flush=True)
