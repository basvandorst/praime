import math, sys
from math import gcd, isqrt
import numpy as np
def run(N):
    r = round(N ** (1 / 3)); m = max(2, round(N ** (1 / 6)))
    seen = set(); A = []; Y = []
    for a in range(1, isqrt(r) + 1):
        for b in range(a, r // a + 1):
            if gcd(a, b) != 1 or a * b in seen: continue
            seen.add(a * b); k = a * b
            x0 = isqrt(4 * k * N); x0 += x0 * x0 < 4 * k * N
            A.append(a); Y.append(b - x0)
    A = np.array(A); Y = np.array(Y, dtype=np.int64); K = len(A)
    groups = {a: np.where(A == a)[0] for a in range(1, A.max() + 1)}
    amax = A.max()
    def energy(Yv):
        tot = 0
        for d in range(-(amax - 1), amax):
            parts = [(Yv[groups[a]][:, None] - Yv[groups[a - d]][None, :]).ravel()
                     for a in range(max(1, 1 + d), min(amax, amax + d) + 1)
                     if len(groups[a]) and len(groups[a - d])]
            if not parts: continue
            D = np.sort(np.concatenate(parts))
            hi = np.searchsorted(D, D + m, side='right')
            tot += len(D) + 2 * int((hi - np.arange(len(D)) - 1).sum())
        return tot - (2 * K * K - K)
    e = energy(Y)
    rng = np.random.default_rng(3)
    er = np.mean([energy(rng.integers(Y.min(), Y.max() + 1, size=K)) for _ in range(3)])
    print(f'N=1e{round(math.log10(N))}: r={r} m={m} K={K}  excess {e:.3e}  random {er:.3e}  '
          f'ratio {e/er:.2f}  (BSG scale K^3/1000 = {K**3/1000:.2e})', flush=True)
for ex in (10, 11, 12):
    run(10 ** ex + 39)
