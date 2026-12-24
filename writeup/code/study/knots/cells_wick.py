# Conditional Wick at cell resolution r: cells = residues (p0/k) for the first r odd primes (3, 5, 7, ...), within class c.
#   W_r(Q31) = sum_cells (W_cell/W) 3 T^{AA}_cell T^{AB}_cell,  W_r(Q13) = 3 T^{BB} T^{AB},  W_r(Q22) = T^{AA} T^{BB} + 2 (T^{AB})^2,
# with T^{XY}_cell the exact cell means of the pair sums (A, B over primes not in the cell set).  Compare with exact Q31, Q13, Q22 (same prime set) as r grows.
import sys, math, numpy as np
P0 = int(sys.argv[1]); u = float(sys.argv[2]); RMAX = int(sys.argv[3]); CELLP = [3, 5, 7, 11, 13, 17, 19, 23][:RMAX]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1
tabs = {int(p): (-np.ones(p, dtype=np.int8)) for p in Q}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
NC = 3 ** RMAX   # cell index base 3 (residue -1, 0, +1 -> 0, 1, 2)
acc = {c: np.zeros((NC, 7)) for c in (1, 3)}   # W, e2A, AB, e2B, e3A*B, A*e3B, e2A*e2B
SEG = 600_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); epsk = np.where(k % 4 == 1, 1, -1).astype(np.int8)
    A = np.zeros(len(k)); PA = np.zeros(len(k)); B = np.zeros(len(k)); PB = np.zeros(len(k)); cell = np.zeros(len(k), dtype=np.int64)
    for p in Q:
        p = int(p); v = tabs[p][k % p]
        if p in CELLP: cell = cell * 3 + (v.astype(np.int64) + 1); continue
        v = v.astype(float)
        if p % 4 == 1: A += v; PA += (v != 0)
        else: B += v * epsk; PB += (v != 0)
    e2A = A * A - PA; e2B = B * B - PB; e3A = A**3 - 3 * A * PA + 2 * A; e3B = B**3 - 3 * B * PB + 2 * B
    for c in (1, 3):
        m = k % 4 == c; cm = cell[m]
        for j, arr in enumerate([np.ones(m.sum()), e2A[m], (A * B)[m], e2B[m], (e3A * B)[m], (A * e3B)[m], (e2A * e2B)[m]]):
            acc[c][:, j] += np.bincount(cm, weights=w[m] * arr, minlength=NC)
print('P = %d, u = %.2f, cell primes %s (excluded from A, B); conditional Wick by resolution r vs exact' % (P, u, CELLP))
for c in (1, 3):
    tot = acc[c].sum(axis=0); Wt = tot[0]; Q31 = tot[4] / Wt; Q13 = tot[5] / Wt; Q22 = tot[6] / Wt
    print('class %d: exact Q31 %+.1f, Q13 %+.1f, Q22 %+.1f' % (c, Q31, Q13, Q22))
    for r in range(0, RMAX + 1):
        # merge cells: keep the first r cell primes -> index // 3^(RMAX - r)
        idx = np.arange(NC) // (3 ** (RMAX - r)); ag = np.zeros((3 ** r, 7))
        for j in range(7): ag[:, j] = np.bincount(idx, weights=acc[c][:, j], minlength=3 ** r)
        ag = ag[ag[:, 0] > 0]; wc = ag[:, 0] / Wt; TAA = ag[:, 1] / ag[:, 0]; TAB = ag[:, 2] / ag[:, 0]; TBB = ag[:, 3] / ag[:, 0]
        print('   r = %d (%3d cells): cond. Wick Q31 %+8.1f  Q13 %+8.1f  Q22 %+8.1f   | cell-mean of exact Q22 per cell minus its Wick: %+8.1f' % (r, len(ag), (wc * 3 * TAA * TAB).sum(), (wc * 3 * TBB * TAB).sum(), (wc * (TAA * TBB + 2 * TAB**2)).sum(), (wc * (ag[:, 6] / ag[:, 0] - TAA * TBB - 2 * TAB**2)).sum()), flush=True)
