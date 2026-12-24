# Sieved-integer window (j = 1 mod 4, coprime to 210) in place of the primes: S^int_k and its z=7 smooth part per k.
# argv: x1 x2 tag  (reads data_{tag}.npz for ks)
import numpy as np, sys, time
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, jacobi_col
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
d = np.load(f"data_{tag}.npz"); ks = d["ks"]; K = len(ks)
js = np.arange(x1, x2, dtype=np.int64); js = js[js % 4 == 1]
for q in (3, 5, 7): js = js[js % q != 0]
J = len(js); print(f"[{tag}] sieved integers J={J}", flush=True)
spf = spf_sieve(int(ks.max()) + 1)
nmax = int(x2 - ks.min() + 1)
core = np.arange(nmax + 1, dtype=np.int64)
for q in range(2, int(nmax ** 0.5) + 1):
    q2 = q * q
    while True:
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
lpf = np.zeros(nmax + 1, dtype=np.int64)
from sympy import primerange
for q in primerange(2, nmax + 1): lpf[q::q] = q
lpfc = lpf[core]
Sint = np.zeros(K, dtype=np.int64); Ssm = np.zeros(K, dtype=np.int64); Nsm = np.zeros(K, dtype=np.int64)
t0 = time.time()
for a, k in enumerate(ks):
    col = jacobi_col(int(k), js, spf).astype(np.int64)
    an = np.abs(js - int(k)); sm = (lpfc[an] <= 7) & (an > 0)
    Sint[a] = col.sum(); Ssm[a] = col[sm].sum(); Nsm[a] = sm.sum()
    if a % 3000 == 0: print(a, round(time.time() - t0), flush=True)
np.savez_compressed(f"int_{tag}.npz", ks=ks, Sint=Sint, Ssm=Ssm, Nsm=Nsm, J=J)
print("done", round(time.time() - t0))
