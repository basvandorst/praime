# Per-family signed sums on the sieved integer reference (levels as ladder.py), class 1, windows a0.1 a0.3 L.  argv: XC tag
import numpy as np, math, sys, time, json
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree, legendre_table
from sympy import primerange
XC = int(sys.argv[1]); tag = sys.argv[2]
WIN = [("a0.1", 0.1), ("a0.3", 0.3), ("L", None)]; NW = 3
LEV = [7, 11, 13, 17, 19, 23, 31, 43, 59, 79, 113, 199, 499]; NL = len(LEV)
CORES = [c for c in range(1, 211) if 210 % c == 0]; cidx = {c: i for i, c in enumerate(CORES)}
top = int(4.2 * XC) + 20
spf = spf_sieve(int(1.06 * XC) + 2)
ks_all = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)
nmax = top
core = np.arange(nmax + 1, dtype=np.int64)
for q in range(2, int(nmax ** 0.5) + 1):
    q2 = q * q
    while True:
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
famc = np.full(nmax + 1, -1, dtype=np.int64)   # family core index of t = |n-k| (−1 = rough)
for c in CORES: famc[core == c] = cidx[c]
famc[0] = -1
del core
spf_grid = np.zeros(nmax + 1, dtype=np.int64)
for q in list(primerange(2, nmax + 1))[::-1]: spf_grid[q::q] = q
grid = np.arange(1, top, 4, dtype=np.int64); NE = len(grid)
r = np.sqrt(grid).round().astype(np.int64); nonsq = (r * r != grid)
sp = spf_grid[grid]; sp[grid == 1] = 1
base = (sp > 7) & nonsq & (grid != 1)
bucket = np.searchsorted(np.array(LEV), sp, side='left'); bucket = np.where(base, bucket, -1)
del spf_grid, sp
def jac(k, arr):
    v = np.ones(len(arr), dtype=np.int8)
    for q in factor(int(k), spf): v = v * legendre_table(q)[arr % q]
    return v
def bounds(k, w):
    if WIN[w][1] is None: return 0, 4 * k
    a = WIN[w][1]; return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
ks = ks_all[ks_all % 4 == 1]; nk = len(ks); NF = 32
B = np.zeros((nk, NW, NF, NL + 1), dtype=np.float32); C = np.zeros((nk, NW, NF, NL + 1), dtype=np.float32)
t0 = time.time()
for i, k in enumerate(ks):
    k = int(k)
    col = jac(k, grid).astype(np.float64)
    d = grid - k; fc = famc[np.abs(d)]; sgn = (d < 0).astype(np.int64)   # sign index 0: n > k (s=+1), 1: n < k
    fam = np.where(fc >= 0, 2 * fc + sgn, -1)
    for w in range(NW):
        x1, x2 = bounds(k, w)
        i1 = int(np.searchsorted(grid, x1)); i2 = int(np.searchsorted(grid, x2))
        b = bucket[i1:i2]; f = fam[i1:i2]; ok = (b >= 0) & (f >= 0)
        idx = f[ok] * (NL + 1) + b[ok]
        B[i, w] = np.bincount(idx, weights=col[i1:i2][ok], minlength=NF * (NL + 1)).reshape(NF, NL + 1)
        C[i, w] = np.bincount(idx, minlength=NF * (NL + 1)).reshape(NF, NL + 1)
    if i % 2000 == 0: print(f"k {i}/{nk} t={time.time()-t0:.0f}s", flush=True)
# cumulative over buckets > l gives level l
Bl = np.cumsum(B[..., ::-1], axis=-1)[..., ::-1][..., 1:NL + 1]; Cl = np.cumsum(C[..., ::-1], axis=-1)[..., ::-1][..., 1:NL + 1]
np.savez_compressed(f"fam_{tag}.npz", ks=ks, B=Bl, C=Cl, cores=np.array(CORES), LEV=np.array(LEV), win=np.array([w[0] for w in WIN]))
print("done", round(time.time() - t0))
