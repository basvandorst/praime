# Per-core signed column sums B_c(k) and counts n_c(k) for all squarefree cores c <= CMAX (individually) and buckets by the
# largest prime factor of the core beyond that. argv: x1 x2 tag. Writes sums_{tag}.npz (per prime group, 16 groups).
import numpy as np, math, sys, time
from sympy import primerange
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
CMAX = 210
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(primes)
G = 16; rng = np.random.default_rng(11); grp = rng.integers(0, G, N)
kmax = int(1.1 * xc) + 1
sq = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(int(0.9 * xc), kmax + 1, dtype=np.int64); ks = ks[(ks % 2 == 1) & sq[ks]]; K = len(ks)
t0 = time.time()
L = np.zeros((N, K), dtype=np.int8)
for i, p in enumerate(primes):
    p = int(p); tab = np.full(p, -1, dtype=np.int8); tab[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1; tab[0] = 0
    L[i] = tab[ks % p]
print("L done", round(time.time() - t0), "N", N, "K", K, flush=True)
nmax = x2 - int(ks.min()) + 1
core = np.arange(nmax + 1, dtype=np.int64)
for q in range(2, int(nmax ** 0.5) + 1):
    q2 = q * q
    while True:
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
# largest prime factor of n (0 for n <= 1)
lpf = np.zeros(nmax + 1, dtype=np.int64)
for q in primerange(2, nmax + 1): lpf[q::q] = q
sqf = [c for c in range(1, CMAX + 1) if core[c] == c]; cidx = {c: i for i, c in enumerate(sqf)}
NB = 4; NC = len(sqf) + NB     # buckets: P+(core) <= 71, (71, 300], (300, 2000], > 2000
cmap = np.full(nmax + 1, -1, dtype=np.int16)
for c, i in cidx.items(): cmap[core == c] = i
big = cmap < 0; lp = lpf[core]
cmap[big & (lp <= 71)] = len(sqf); cmap[big & (lp > 71) & (lp <= 300)] = len(sqf) + 1
cmap[big & (lp > 300) & (lp <= 2000)] = len(sqf) + 2; cmap[big & (lp > 2000)] = len(sqf) + 3
cmap[0] = len(sqf) + 3   # n = 0 (k = p): symbol 0 anyway
print("core done", round(time.time() - t0), "NC", NC, flush=True)
Bg = np.zeros((NC, G, K), dtype=np.int16); ng = np.zeros((NC, G, K), dtype=np.int16)
ar = np.arange(K)
for i, p in enumerate(primes):
    n = int(p) - ks; ci = cmap[np.abs(n)]; row = L[i]
    np.add.at(Bg[:, grp[i], :], (ci, ar), row)
    np.add.at(ng[:, grp[i], :], (ci, ar), 1)
print("sums done", round(time.time() - t0), flush=True)
np.savez_compressed(f"sums_{tag}.npz", ks=ks, Bg=Bg, ng=ng, primes=primes, grp=grp, cores=np.array(sqf), xc=xc, x1=x1, x2=x2)
print("saved", round(time.time() - t0))
