import math
from math import gcd, isqrt
import numpy as np
N = 58557740025342264479
r = round(0.25 * N ** 0.2); m = round(2 * N ** 0.2)
rows = []
for a in range(1, r + 1):
    for b in range(1, r // a + 1):
        if gcd(a, b) == 1:
            k = a * b; x0 = isqrt(4 * k * N); x0 += x0 * x0 < 4 * k * N
            rows.append((a, b, k, b - x0))
def sqfree_part(k):
    c, d = 1, 2
    while d * d <= k:
        while k % (d * d) == 0: k //= d * d
        if k % d == 0: c *= d; k //= d
        d += 1
    return c * k
def energy(sub, Yv):
    A = np.array([s[0] for s in sub]); r_ = A.max()
    groups = {a: np.where(A == a)[0] for a in range(1, r_ + 1)}
    tot = 0
    for d in range(-(r_ - 1), r_):
        parts = [(Yv[groups[a]][:, None] - Yv[groups[a - d]][None, :]).ravel()
                 for a in range(max(1, 1 + d), min(r_, r_ + d) + 1)
                 if len(groups[a]) and len(groups[a - d])]
        if not parts: continue
        D = np.sort(np.concatenate(parts))
        hi = np.searchsorted(D, D + m, side='right')
        tot += len(D) + 2 * int((hi - np.arange(len(D)) - 1).sum())
    K = len(sub)
    return tot - (2 * K * K - K)
rng = np.random.default_rng(2)
seen = set(); one_per_k = []
for s in rows:
    if s[2] not in seen: seen.add(s[2]); one_per_k.append(s)
sqf = [s for s in one_per_k if sqfree_part(s[2]) == s[2]]
nonsq = [s for s in rows if sqfree_part(s[2]) == s[2]]
for name, sub in (('all pairs', rows), ('one pair per product', one_per_k),
                  ('squarefree products only', nonsq), ('one per product, squarefree', sqf)):
    Y = np.array([s[3] for s in sub], dtype=np.int64)
    e = energy(sub, Y)
    er = np.mean([energy(sub, rng.integers(Y.min(), Y.max() + 1, size=len(sub))) for _ in range(2)])
    print(f'{name:30s} K={len(sub):6d}  excess {e:.3e}  random {er:.3e}  ratio {e/er:6.2f}', flush=True)
