# Diagnostic: per residue class k mod 4, variance, kurtosis and tails of S_k (all odd primes), P0, u from argv.
import sys, math, numpy as np
P0 = int(sys.argv[1]); u = float(sys.argv[2])
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; N = len(Q); P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1
tabs = [(-np.ones(p, dtype=np.int8)) for p in Q]
for t, p in zip(tabs, Q): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
acc = {1: np.zeros(9), 3: np.zeros(9)}   # W, W S^2, W S^4, W|S|, tail 2.5, tail 3, W A^2, W B^2, W A B
sig_pool = math.sqrt(float(sys.argv[3]))
SEG = 4_000_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; ksign = np.where(k % 4 == 1, 1, -1).astype(np.int32)
    A = np.zeros(len(k), dtype=np.int32); B = np.zeros(len(k), dtype=np.int32)
    for p, t in zip(Q, tabs):
        v = t[k % p].astype(np.int32)
        if p % 4 == 1: A += v
        else: B += v
    w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
    for cls in (1, 3):
        m = (k % 4 == cls); S = (A[m] + (1 if cls == 1 else -1) * B[m]).astype(float); ww = w[m]
        Am = A[m].astype(float); Bm = B[m].astype(float)
        acc[cls] += [ww.sum(), (ww * S * S).sum(), (ww * S**4).sum(), (ww * np.abs(S)).sum(), ww[np.abs(S) > 2.5 * sig_pool].sum(), ww[np.abs(S) > 3 * sig_pool].sum(), (ww * Am * Am).sum(), (ww * Bm * Bm).sum(), (ww * Am * Bm).sum()]
        # also the cross term per class
    if lo == 1:
        for cls in (1, 3):
            m = (k % 4 == cls); print('class %d (first segment): E[A^2]=%.2f E[B^2]=%.2f E[AB]=%.2f' % (cls, (w[m] * A[m]**2).sum() / w[m].sum(), (w[m] * B[m]**2).sum() / w[m].sum(), (w[m] * A[m] * B[m]).sum() / w[m].sum()))
for cls in (1, 3):
    W, W2, W4, WA, T25, T3, WA2, WB2, WAB = acc[cls]; m2 = W2 / W; m4 = W4 / W
    print('k = %d mod 4: E[A^2] = %.3f, E[B^2] = %.3f, E[AB] = %.3f, cross deficit -(2 eps) E[AB] = %+.2f' % (cls, WA2 / W, WB2 / W, WAB / W, -2 * (1 if cls == 1 else -1) * WAB / W))
    print('k = %d mod 4: weight share %.3f, Var = %.3f, kappa4/Var^2 = %+.4f, E|S| = %.3f, tails beyond 2.5/3 sigma_pool: %.5f %.5f' % (cls, W / sum(acc[c][0] for c in (1, 3)), m2, (m4 - 3 * m2 * m2) / m2**2, WA / W, T25 / W, T3 / W), flush=True)
