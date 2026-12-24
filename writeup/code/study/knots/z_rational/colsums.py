import numpy as np, sympy, sys, time
from sympy import primerange
x1, x2 = 300000, 400000
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64)
N = len(primes)
G = 16
rng = np.random.default_rng(1)
grp = rng.integers(0, G, N)
kmax = int(5.5 * xc) + 1
kmin = int(0.2 * xc)
# odd squarefree k
sq = np.ones(kmax + 1, dtype=bool)
sq[0] = False
for q in range(2, int(kmax ** 0.5) + 1):
    sq[q * q::q * q] = False
ks = np.arange(kmin, kmax + 1, dtype=np.int64)
ks = ks[(ks % 2 == 1) & sq[ks]]
K = len(ks)
print("N", N, "K", K, flush=True)
S = np.zeros((G, K), dtype=np.int32)
t0 = time.time()
for i, p in enumerate(primes):
    p = int(p)
    tab = np.zeros(p, dtype=np.int8)
    r = (np.arange(1, p, dtype=np.int64) ** 2) % p
    tab[r] = 1
    tab[tab == 0] = -1
    tab[0] = 0
    S[grp[i]] += tab[ks % p]
    if i % 500 == 0:
        print(i, time.time() - t0, flush=True)
Ng = np.bincount(grp, minlength=G)
np.savez_compressed("colsums.npz", ks=ks, S=S, Ng=Ng, primes=primes, grp=grp, xc=xc)
print("done", time.time() - t0)
