# Smooth-rough cross term of the k ~ p Legendre column vs the dual small-m part.
# argv: x1 x2 tag [M]   (cell; primes p = 1 mod 4; moduli k = 1 mod 4 odd squarefree, k/xc in [0.9, 1.1])
# Writes data_{tag}.npz with per-k: S, S_sm(z) for z in (7, 13), X(m) for m <= M, symbols (q/k) for q <= 13, counts per core.
import numpy as np, sys, time, math
from sympy import primerange
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
M = int(sys.argv[4]) if len(sys.argv) > 4 else 30
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(primes)
kmax = int(1.1 * xc) + 1; kmin = int(0.9 * xc)
sq = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(kmin, kmax + 1, dtype=np.int64); ks = ks[(ks % 4 == 1) & sq[ks]]; K = len(ks)
print(f"[{tag}] N={N} K={K} xc={xc:.1f}", flush=True)
t0 = time.time()
# Legendre table L[i, j] = (p_i / k_j) = (k_j / p_i)
L = np.zeros((N, K), dtype=np.int8)
for i, p in enumerate(primes):
    p = int(p); tab = np.full(p, -1, dtype=np.int8); tab[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1; tab[0] = 0
    L[i] = tab[ks % p]
S = L.sum(axis=0, dtype=np.int64)
print("L done", round(time.time() - t0), flush=True)
# squarefree cores and largest prime factor of |n|, n = p - k
nmax = int(x2 - kmin + 1)
core = np.arange(nmax + 1, dtype=np.int64)
for q in range(2, int(nmax ** 0.5) + 1):
    q2 = q * q
    while True:
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
lpf = np.zeros(nmax + 1, dtype=np.int64)
for q in primerange(2, nmax + 1): lpf[q::q] = q
lpf_core = lpf[core]
zs = (7, 13)
S_sm = {z: np.zeros(K, dtype=np.int64) for z in zs}
# per-core counts for smooth cores (divisors of 2*3*5*7*11*13), both sides
smcores = [c for c in range(1, 30031) if core[c] == c and lpf_core[c] <= 13]
cidx = {c: i for i, c in enumerate(smcores)}
cnt = np.zeros((2, len(smcores), K), dtype=np.int32)   # side 0: p > k (+), side 1: p < k (-)
for i, p in enumerate(primes):
    n = int(p) - ks; an = np.abs(n); c = core[an]; lp = lpf_core[an]
    for z in zs:
        m = (lp <= z) & (an > 0); S_sm[z] += L[i] * m
    m = (lp <= 13) & (an > 0)
    ci = np.array([cidx[int(x)] for x in c[m]]); side = (n[m] < 0).astype(int)
    np.add.at(cnt, (side, ci, np.nonzero(m)[0]), 1)
print("shifts done", round(time.time() - t0), flush=True)
# symbols (q/k) for q <= 13 (q = 2: (2/k) by k mod 8)
qs = [2, 3, 5, 7, 11, 13]
sym = np.zeros((len(qs), K), dtype=np.int8)
sym[0] = np.where(ks % 8 == 1, 1, np.where(ks % 8 == 5, -1, 0))
for a, q in enumerate(qs[1:], 1):
    tab = np.full(q, -1, dtype=np.int8); tab[(np.arange(1, q) ** 2) % q] = 1; tab[0] = 0
    sym[a] = tab[ks % q]
# dual small-m part: X(m) = Re sum_p e(m p / k), m = 1..M
X = np.zeros((M, K))
ch = 1500
for j0 in range(0, K, ch):
    kk = ks[j0:j0 + ch].astype(float)
    ph = np.exp(2j * np.pi * (primes[:, None] / kk[None, :]))   # N x ch
    cur = np.ones_like(ph)
    for m in range(1, M + 1):
        cur = cur * ph
        X[m - 1, j0:j0 + ch] = cur.sum(axis=0).real
print("X done", round(time.time() - t0), flush=True)
np.savez_compressed(f"data_{tag}.npz", ks=ks, S=S, S_sm7=S_sm[7], S_sm13=S_sm[13], X=X, sym=sym, qs=np.array(qs),
                    cnt=cnt, smcores=np.array(smcores), primes=primes, xc=xc, x1=x1, x2=x2)
print("saved", round(time.time() - t0))
