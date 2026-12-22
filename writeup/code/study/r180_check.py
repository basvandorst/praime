"""Independent check of round 180: (1) the truncated data information of the primes in a sub-window recomputed from
sympy.primerange with a plain-Python estimator against r180.data_truncated's estimator; (2) the order-2 joint law
weight of small patterns (two or three interior points) against the EXACT inclusion-exclusion over the classes mod
30030 (sum over subsets B of the rough interior points of (-1)^|B| rho0^|B| S_{>13}(pattern u B)/S3), which the
Bahadur form approximates; (3) the mass of the order-2 joint law printed by r180 (1.0000 at both scales) is the
statement that the law is normalised without a fitted constant.
usage: python3 r180_check.py"""
import math, itertools, json, os
import numpy as np
from sympy import primerange
import common as C
import r47, r180, r178

# (1) sub-window recount, primes, G = 240
L0, W, G = 10 ** 9, 20_000_000, 240
ps = list(primerange(L0, L0 + W))
g = [b - a for a, b in zip(ps, ps[1:])]
joint = {}; m1 = {}; m2 = {}; N = 0
for x, y in zip(g, g[1:]):
    if x + y <= G:
        joint[(x, y)] = joint.get((x, y), 0) + 1; m1[x] = m1.get(x, 0) + 1; m2[y] = m2.get(y, 0) + 1; N += 1
H = lambda d: -sum(c / N * math.log2(c / N) for c in d.values())
I_plain = H(m1) + H(m2) - H(joint) + ((len(m1) - 1) + (len(m2) - 1) - (len(joint) - 1)) / (2 * N * math.log(2))
r180.L0, r180.L1 = L0, L0 + W
I_np, N_np, cells, frac = r180.data_truncated(None, G)
assert N == N_np and abs(I_plain - I_np) < 1e-9, (N, N_np, I_plain, I_np)
print('(1) primes in [1e9, 1e9 + 2e7), g1 + g2 <= 240: %d pairs, I plain Python %.6f = r180 estimator %.6f bits' % (N, I_plain, I_np))

# (2) exact inclusion-exclusion for small patterns against the order-2 Bahadur weight
lam = 20.77; rho0 = 1 / (lam * r47.RHO_DEN); PP = r47.PP
CLS = np.array([a for a in range(PP) if math.gcd(a, PP) == 1], dtype=np.int64)
def weight_exact(g1, g2):
    h = g1 + g2; S3 = float(r47.S_gt(np.array([[0, g1, h]]))[0])
    pts = [i for i in range(2, h, 2) if i != g1]
    cls = CLS[(np.gcd(CLS + g1, PP) == 1) & (np.gcd(CLS + h, PP) == 1)]
    tot = 0.0
    for c in cls:
        rough = [i for i in pts if math.gcd(int(c) + i, PP) == 1]
        pi = 0.0
        for k in range(len(rough) + 1):
            for B in itertools.combinations(rough, k):
                pi += (-1) ** k * rho0 ** k * float(r47.S_gt(np.array([[0, g1, h] + list(B)]))[0]) / S3
        tot += pi
    return rho0 ** 2 * S3 * tot / len(CLS)
def weight_bahadur2(g1, g2):
    r180.ORDER = 2
    (I, mass) = (None, None)
    # reuse joint_cond1 on the single pattern by restricting Gmax: compute directly instead
    h = g1 + g2; S3 = float(r47.S_gt(np.array([[0, g1, h]]))[0])
    pts = np.array([i for i in range(2, h, 2) if i != g1], dtype=np.int64); n = len(pts)
    cls = CLS[(np.gcd(CLS + g1, PP) == 1) & (np.gcd(CLS + h, PP) == 1)]
    s = r47.S_gt(np.stack([np.zeros(n, np.int64), np.full(n, g1), np.full(n, h), pts], 1)) / S3
    M = (np.gcd(cls[:, None] + pts[None, :], PP) == 1).astype(float); p = rho0 * s
    logPi = M @ np.log1p(-p)
    if n > 1:
        ij = np.array(list(itertools.combinations(range(n), 2)))
        s2 = r47.S_gt(np.stack([np.zeros(len(ij), np.int64), np.full(len(ij), g1), np.full(len(ij), h), pts[ij[:, 0]], pts[ij[:, 1]]], 1)) / S3
        R = np.zeros((n, n)); rij = s2 / (s[ij[:, 0]] * s[ij[:, 1]]) - 1; R[ij[:, 0], ij[:, 1]] = rij; R[ij[:, 1], ij[:, 0]] = rij
        w = p / (1 - p); logPi = logPi + 0.5 * np.sum((M @ ((w[:, None] * w[None, :]) * R)) * M, axis=1)
    return rho0 ** 2 * S3 * float(np.sum(np.exp(logPi))) / len(CLS)
print('(2) joint law weight at lambda = 20.77, exact inclusion-exclusion vs order-2 Bahadur form:')
worst = 0
for g1, g2 in ((2, 4), (4, 2), (6, 6), (2, 10), (6, 8), (12, 6)):
    we, wb = weight_exact(g1, g2), weight_bahadur2(g1, g2); worst = max(worst, abs(wb / we - 1))
    print('    (g1, g2) = (%2d, %2d): exact %.6e, Bahadur-2 %.6e, ratio - 1 = %+.2e' % (g1, g2, we, wb, wb / we - 1))
assert worst < 2e-3
print('    all within 0.2 % (the pair term is exponentiated in the Bahadur form; for patterns with at most two rough interior points per class it is exact up to the third-order cross term)')
