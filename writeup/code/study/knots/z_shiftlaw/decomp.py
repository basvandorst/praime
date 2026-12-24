# Exact squarefree-core decomposition of the Legendre columns at the k ~ p peak. argv: x1 x2 tag
import numpy as np, math, sys, time
from sympy import primerange
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(primes)
cls8 = (primes % 8 == 1).astype(int)          # 1: p = 1 mod 8, 0: p = 5 mod 8
G = 16; rng = np.random.default_rng(11); grp = rng.integers(0, G, N); gg = grp * 2 + cls8   # 32 groups
kmax = int(1.1 * xc) + 1
sq = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(int(0.9 * xc), kmax + 1, dtype=np.int64); ks = ks[(ks % 2 == 1) & sq[ks]]; K = len(ks)
# Legendre matrix L[p, k] = (k/p) = (p/k)
L = np.zeros((N, K), dtype=np.int8); t0 = time.time()
for i, p in enumerate(primes):
    p = int(p); tab = np.full(p, -1, dtype=np.int8); tab[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1; tab[0] = 0
    L[i] = tab[ks % p]
print("L done", round(time.time() - t0), "N", N, "K", K, flush=True)
# squarefree core table for |n| <= nmax
nmax = x2 - int(ks.min()) + 1
core = np.arange(nmax + 1, dtype=np.int64)
for q in range(2, int(nmax ** 0.5) + 1):
    q2 = q * q
    while True:
        idx = np.nonzero(core[::1] % q2 == 0)[0] if False else None
        break
# faster: divide out q^2 repeatedly
core = np.arange(nmax + 1, dtype=np.int64)
for q in range(2, int(nmax ** 0.5) + 1):
    q2 = q * q
    for _ in range(40):
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
print("core done", round(time.time() - t0), flush=True)
cores = [1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23, 26, 29, 30]   # tracked cores; the rest -> index len(cores)
cidx = {c: i for i, c in enumerate(cores)}; NC = len(cores) + 1
# per-group sums: Bg[c, g, k] (signed symbol sums) and ng[c, g, k] (counts), plus Sg[g, k], and counts of +/- square shifts
Bg = np.zeros((NC, 2 * G, K), dtype=np.int32); ng = np.zeros((NC, 2 * G, K), dtype=np.int32)
Nplus1 = np.zeros(K, int); Nminus1 = np.zeros(K, int)
cmap = np.full(nmax + 1, NC - 1, dtype=np.int16)
for c, i in cidx.items(): cmap[core == c] = i
for i, p in enumerate(primes):
    n = int(p) - ks; an = np.abs(n); ci = cmap[an]; row = L[i]
    np.add.at(Bg[:, gg[i], :], (ci, np.arange(K)), row)
    np.add.at(ng[:, gg[i], :], (ci, np.arange(K)), 1)
    s1 = (ci == 0); Nplus1 += s1 & (n > 0); Nminus1 += s1 & (n < 0)
print("sums done", round(time.time() - t0), flush=True)
np.savez_compressed(f"sums_{tag}.npz", ks=ks, Bg=Bg, ng=ng, Nplus1=Nplus1, Nminus1=Nminus1, primes=primes, gg=gg, cores=np.array(cores), xc=xc)
# top columns by |S| per prime class, for P6
S_all = Bg.sum(axis=(0, 1)); S1 = Bg[:, 1::2, :].sum(axis=(0, 1)); S5 = Bg[:, 0::2, :].sum(axis=(0, 1))
np.savez_compressed(f"cols_{tag}.npz", ks=ks, S_all=S_all, S1=S1, S5=S5)
print("saved", round(time.time() - t0))
