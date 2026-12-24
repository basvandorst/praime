# For the proof beyond u = 3/2 (KNOTS 9q remark 1): measure the pair-averaged short character sums that the non-square part consists of:
#   T_a(L) = W^-2 sum_{p != p'} (pp')^{-1/2} sum_{l <= L, l != square, 2 square} chi_{pp'}(l)      (unweighted by Phihat; L = fraction of pp'/X_a)
# versus the sizes sqrt(L) (random) and the Burgess scale.  Also the Phihat-weighted version actually entering, per a.  P = 397 and 1997, u = 1.2, 1.4.
import sys, math, numpy as np
def phihat(y):
    z = 2 * math.pi * np.asarray(y, float); return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z**4 - 6 * z**2 + 3)
for P0 in (400, 2000):
    s = np.ones(P0 + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P0**0.5) + 1):
        if s[i]: s[i*i::i] = False
    Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1]; N = len(Q); P = int(Q[-1]); w = Q**-0.5; W2 = w.sum()**2 - (w * w).sum()
    tabs = [(-np.ones(p, dtype=np.int8)) for p in Q]
    for t, p in zip(tabs, Q): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
    LMAX = 4000; L = np.arange(1, LMAX + 1)
    V = np.zeros((N, LMAX))                               # V[i, l-1] = (l/p_i)
    for i, (p, t) in enumerate(zip(Q, tabs)): V[i] = t[L % p]
    sq = np.array([math.isqrt(int(l))**2 == l or (l % 2 == 0 and math.isqrt(l // 2)**2 == l // 2) for l in L])
    # R_w(l) = sum_{p != p'} (pp')^{-1/2} chi_{pp'}(l) = (sum_p (l/p)/sqrt p)^2 - sum_{p not | l} 1/p
    S1 = (w[:, None] * V).sum(axis=0); sig = ((V != 0) * (1 / Q)[:, None]).sum(axis=0); Rw = S1 * S1 - sig
    Rns = np.where(sq, 0.0, Rw); cum = np.cumsum(Rns)
    print('P = %d (N = %d, W^2 = %.2f): cumulative sum_{l<=L, ns} R_w(l) / W^2 at L = 10, 30, 100, 300, 1000, 4000: %s   [a random-sign model gives ~ +-sqrt(L) * sigma; the squares removed would be -sqrt(L)]' % (P, N, W2, ', '.join('%+.3f' % (cum[l - 1] / W2) for l in (10, 30, 100, 300, 1000, 4000))))
    for u in (1.2, 1.4):
        M = P ** u
        for a in (1, 3):
            X = M / a / a; PP = np.outer(Q, Q).astype(float); ww = np.outer(w, w); np.fill_diagonal(ww, 0.0)
            # exact non-square dual part for index a, kernel units: (X/Den) sum_pairs (pp')^{-1/2} sum_{l ns} chi(l) Phihat(l X / pp')  / (W^2/N)
            Den = N * 4 / math.pi**2 * M * 3 * math.sqrt(2 * math.pi) / 2
            tot = 0.0
            for i in range(N):
                for j in range(N):
                    if i == j: continue
                    chi = V[i] * V[j]; ph = phihat(L * X / PP[i, j]); tot += ww[i, j] * (chi[~sq] * ph[~sq]).sum()
            print('   u = %.1f, a = %d (X = %.0f): non-square dual part (l <= %d) = %+.4f kernel units' % (u, a, X, LMAX, X * tot / Den / (W2 / N)), flush=True)
