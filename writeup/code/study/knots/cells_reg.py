# Registered-grade measurement for 9t at a fresh P (3000) and u (1.5): cell variances by (k mod 8, (k/3), (k/5), (k/7)) per class, marginal DeltaVar per p0
# in terms of eps = (p0/k), mixture vs within-cell kurtosis.  To be compared with the prediction file written BEFORE this run (cells_reg_pred.txt).
import sys, math, numpy as np
P0 = int(sys.argv[1]); u = float(sys.argv[2]); SMALL = [int(x) for x in sys.argv[3].split(',')]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; N = len(Q); P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1
tabs = [(-np.ones(p, dtype=np.int8)) for p in Q]
for t, p in zip(tabs, Q): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
NC = 2 ** (1 + len(SMALL)); acc = {1: np.zeros((NC, 3)), 3: np.zeros((NC, 3))}
SEG = 4_000_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; epsk = np.where(k % 4 == 1, 1, -1).astype(np.int32)
    A = np.zeros(len(k), dtype=np.int32); B = np.zeros(len(k), dtype=np.int32)
    for p, t in zip(Q, tabs):
        v = t[k % p].astype(np.int32)
        if p % 4 == 1: A += v
        else: B += v
    w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
    cell = (((k % 8) == 1) | ((k % 8) == 7)).astype(np.int64)        # bit 0: (2/k) = +1
    for j, p0 in enumerate(SMALL):
        t = tabs[list(Q).index(p0)]; v = t[k % p0].astype(np.int32)
        if p0 % 4 == 3: v = v * epsk                                    # (p0/k) = (k/p0) * (-1)^{(k-1)/2 (p0-1)/2}
        cell += ((v == 1).astype(np.int64)) << (j + 1)
    for cls in (1, 3):
        m = (k % 4 == cls); S = (A[m] + (1 if cls == 1 else -1) * B[m]).astype(float); ww = w[m]; c = cell[m]
        acc[cls][:, 0] += np.bincount(c, weights=ww, minlength=NC); acc[cls][:, 1] += np.bincount(c, weights=ww * S * S, minlength=NC); acc[cls][:, 2] += np.bincount(c, weights=ww * S**4, minlength=NC)
print('P = %d, u = %.2f, cells by ((2/k), (3/k), (5/k), (7/k)) = %d cells per class' % (P, u, NC))
for cls in (1, 3):
    a = acc[cls]; Wt = a[:, 0].sum(); s2 = a[:, 1].sum() / Wt; s4 = a[:, 2].sum() / Wt; k4 = s4 - 3 * s2 * s2
    wc = a[:, 0] / Wt; v = a[:, 1] / a[:, 0]; m4 = a[:, 2] / a[:, 0]
    mix = 3 * ((wc * v * v).sum() - (wc * v).sum() ** 2); within = (wc * (m4 - 3 * v * v)).sum()
    print('class k = %d mod 4: Var %.2f, kappa4/Var^2 = %+.4f = mixture %+.4f + within-cell %+.4f; cell-variance sd %.1f' % (cls, s2, k4 / s2**2, mix / s2**2, within / s2**2, math.sqrt((wc * v * v).sum() - (wc * v).sum() ** 2)))
    idx = np.arange(NC)
    for j, name in enumerate(['(2/k)'] + ['(%d/k)' % p0 for p0 in SMALL]):
        b = (idx >> j) & 1; v0 = a[b == 0, 1].sum() / a[b == 0, 0].sum(); v1 = a[b == 1, 1].sum() / a[b == 1, 0].sum()
        print('   %-6s: Var(eps=-1) = %.2f, Var(eps=+1) = %.2f, DeltaVar = %+.2f' % (name, v0, v1, v1 - v0), flush=True)
