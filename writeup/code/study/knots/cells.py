# Is the within-class non-Gaussianity a MIXTURE of Gaussians with residue-dependent variances?  Cells = (k mod 8, (k/3), (k/5), (k/7), (k/11)) inside class k mod 4;
# per cell W, S^2, S^4.  Mixture kurtosis 3 Var_cells(sigma_c^2) vs measured kappa4; within-cell kurtosis.  P0, u from argv.  All odd primes, Phi_4 window.
import sys, math, numpy as np
P0 = int(sys.argv[1]); u = float(sys.argv[2]); SMALL = [3, 5, 7, 11]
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
    k = k[sq & (k % 2 == 1)]
    A = np.zeros(len(k), dtype=np.int32); B = np.zeros(len(k), dtype=np.int32)
    for p, t in zip(Q, tabs):
        v = t[k % p].astype(np.int32)
        if p % 4 == 1: A += v
        else: B += v
    w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
    cell = ((k % 8) // 4).astype(np.int64)        # bit 0: k mod 8 in {5,7} vs {1,3}
    for j, p0 in enumerate(SMALL):
        t = tabs[list(Q).index(p0)]; v = t[k % p0]; cell += ((v == 1).astype(np.int64)) << (j + 1)   # (k/p0) = +1 -> bit set; (k/p0) = 0 (p0 | k) grouped with -1
    for cls in (1, 3):
        m = (k % 4 == cls); S = (A[m] + (1 if cls == 1 else -1) * B[m]).astype(float); ww = w[m]; c = cell[m]
        acc[cls][:, 0] += np.bincount(c, weights=ww, minlength=NC); acc[cls][:, 1] += np.bincount(c, weights=ww * S * S, minlength=NC); acc[cls][:, 2] += np.bincount(c, weights=ww * S**4, minlength=NC)
print('P = %d, u = %.2f, cells by (k mod 8, (k/3), (k/5), (k/7), (k/11)) = %d cells per class' % (P, u, NC))
for cls in (1, 3):
    a = acc[cls]; Wt = a[:, 0].sum(); s2 = a[:, 1].sum() / Wt; s4 = a[:, 2].sum() / Wt; k4 = s4 - 3 * s2 * s2
    wc = a[:, 0] / Wt; v = a[:, 1] / a[:, 0]; m4 = a[:, 2] / a[:, 0]
    mix = 3 * ((wc * v * v).sum() - (wc * v).sum() ** 2); within = (wc * (m4 - 3 * v * v)).sum()
    print('class k = %d mod 4: Var %.2f, kappa4 = %.0f (kappa4/Var^2 = %+.4f) = mixture part %.0f (%+.4f) + within-cell part %.0f (%+.4f); cell variances: min %.1f, max %.1f, sd %.1f' % (cls, s2, k4, k4 / s2**2, mix, mix / s2**2, within, within / s2**2, v.min(), v.max(), math.sqrt((wc * v * v).sum() - (wc * v).sum() ** 2)))
    # marginal variances by each factor
    idx = np.arange(NC)
    for j, name in enumerate(['k mod 8 (1,3 | 5,7)'] + ['(k/%d) (-1,0 | +1)' % p0 for p0 in SMALL]):
        b = (idx >> j) & 1; v0 = a[b == 0, 1].sum() / a[b == 0, 0].sum(); v1 = a[b == 1, 1].sum() / a[b == 1, 0].sum()
        print('   %-24s: Var = %.2f | %.2f   (difference %+.2f)' % (name, v0, v1, v1 - v0), flush=True)
