# Column sums split by prime class: S1 = sum_{p=1(4)} (k*/p), S3 = sum_{p=3(4)} (k*/p), k* = +-k = 1 mod 4, cell [450000,600000) sharp.
# A1 = S1+S3 (conductor k), A2 = S1-S3 (conductor 4k); S_k = S1 is the 9ww column sum.
import numpy as np, time
from sympy import primerange
x1, x2 = 450000, 600000; xc = (x1 * x2) ** 0.5
primes = np.array(list(primerange(x1, x2)), dtype=np.int64); N = len(primes); G = 16
rng = np.random.default_rng(11); grp = rng.integers(0, G, N)
kmax = int(5.5 * xc) + 2
sq = np.ones(kmax + 1, dtype=bool); sq[0] = False
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(1, kmax + 1, dtype=np.int64); ks = ks[(ks % 2 == 1) & sq[ks]]
ks = ks[((ks >= 0.3 * xc) & (ks < 2.0 * xc)) | ((ks >= 4.0 * xc) & (ks < 5.5 * xc))]
kstar = np.where(ks % 4 == 1, ks, -ks)
K = len(ks); print('N', N, 'K', K, 'xc', xc, flush=True)
S1 = np.zeros((G, K), dtype=np.int32); S3 = np.zeros((G, K), dtype=np.int32)
t0 = time.time()
for i, p in enumerate(primes):
    p = int(p); tab = np.zeros(p, dtype=np.int8)
    r = (np.arange(1, p, dtype=np.int64) ** 2) % p; tab[r] = 1; tab[tab == 0] = -1; tab[0] = 0
    v = tab[kstar % p]
    if p % 4 == 1: S1[grp[i]] += v
    else: S3[grp[i]] += v
    if i % 2000 == 0: print(i, round(time.time() - t0), flush=True)
cls = (primes % 4 == 1).astype(np.int8)
np.savez_compressed('colsums_all.npz', ks=ks, S1=S1, S3=S3, primes=primes, grp=grp, cls=cls, xc=xc)
print('done', round(time.time() - t0))
