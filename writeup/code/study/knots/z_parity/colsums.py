# Column sums S_k = sum_{p in cell, p = 1 mod 4} (k/p) for odd squarefree k, fresh cell [450000, 600000).
# k in [0.2, 6] xc fully; k in (6, 20] xc with a 1-in-10 deterministic subsample (every 10th odd squarefree k).
# 16 prime groups for the bootstrap. int8 Legendre tables per prime, int32 accumulators.
import numpy as np, time, sys
from sympy import primerange
x1, x2 = 450000, 600000
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64)
N = len(primes); G = 16
rng = np.random.default_rng(11); grp = rng.integers(0, G, N)
kmax = int(20 * xc) + 1
sq = np.ones(kmax + 1, dtype=bool); sq[0] = False
for q in range(2, int(kmax ** 0.5) + 1):
    sq[q * q::q * q] = False
ks = np.arange(1, kmax + 1, dtype=np.int64)
ks = ks[(ks % 2 == 1) & sq[ks]]
full = ks <= 6 * xc
far = (~full) & (np.arange(len(ks)) % 10 == 0)
ks = ks[full | far]
ks = ks[ks >= int(0.2 * xc)]
K = len(ks); print("N", N, "K", K, "xc", xc, flush=True)
S = np.zeros((G, K), dtype=np.int32)
t0 = time.time()
for i, p in enumerate(primes):
    p = int(p)
    tab = np.zeros(p, dtype=np.int8)
    r = (np.arange(1, p, dtype=np.int64) ** 2) % p
    tab[r] = 1; tab[tab == 0] = -1; tab[0] = 0
    S[grp[i]] += tab[ks % p]
    if i % 1000 == 0: print(i, round(time.time() - t0), flush=True)
Ng = np.bincount(grp, minlength=G)
np.savez_compressed("colsums.npz", ks=ks, S=S, Ng=Ng, primes=primes, grp=grp, xc=xc)
print("done", round(time.time() - t0))
