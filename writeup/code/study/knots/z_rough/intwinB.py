import numpy as np, sys, time
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, jacobi_col
from sympy import primerange
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
xc = (x1 * x2) ** 0.5; kmax = int(1.1 * xc) + 1; kmin = int(0.9 * xc)
sq = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(kmin, kmax + 1, dtype=np.int64); ks = ks[(ks % 4 == 1) & sq[ks]]; K = len(ks)
js = np.arange(x1, x2, dtype=np.int64); js = js[js % 4 == 1]
for q in (3, 5, 7): js = js[js % q != 0]
J = len(js); print(f"[{tag}] K={K} J={J}", flush=True)
spf = spf_sieve(kmax + 1)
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
lpfc = lpf[core]
Sint = np.zeros(K, dtype=np.int64); Ssm = np.zeros(K, dtype=np.int64); Nsm = np.zeros(K, dtype=np.int64)
t0 = time.time()
for a, k in enumerate(ks):
    col = jacobi_col(int(k), js, spf).astype(np.int64)
    an = np.abs(js - int(k)); sm = (lpfc[an] <= 7) & (an > 0)
    Sint[a] = col.sum(); Ssm[a] = col[sm].sum(); Nsm[a] = sm.sum()
qs = [2, 3, 5, 7]; sym = np.zeros((4, K), dtype=np.int8)
sym[0] = np.where(ks % 8 == 1, 1, np.where(ks % 8 == 5, -1, 0))
for a, q in enumerate(qs[1:], 1):
    tab = np.full(q, -1, dtype=np.int8); tab[(np.arange(1, q) ** 2) % q] = 1; tab[0] = 0; sym[a] = tab[ks % q]
np.savez_compressed(f"int_{tag}.npz", ks=ks, Sint=Sint, Ssm=Ssm, Nsm=Nsm, J=J, sym=sym)
print("done", round(time.time() - t0))
