# Per-element column means c(N) = (1/K) sum_{k in band} (N/k) for every N = 1 mod 4 in the window [x1, x2),
# with the band k in [0.9, 1.1] xc, k = 1 mod 4 odd squarefree (z_rough conventions).
# Decomposition: c = c_sq (shifts |k - N| = m^2) + c_rest. Classes of N: prime, sieved by z (coprime to primes <= z),
# semiprime with both factors > 499, has small factor. argv: x1 x2 tag
import numpy as np, sys, time
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, jacobi_col, odd_squarefree
from sympy import primerange, isprime
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
xc = (x1 * x2) ** 0.5
kmin, kmax = int(0.9 * xc), int(1.1 * xc) + 1
spf = spf_sieve(max(kmax, x2) + 1)
ks = odd_squarefree(kmin, kmax + 1, spf); ks = ks[ks % 4 == 1]; K = len(ks)
js = np.arange(x1, x2, dtype=np.int64); js = js[js % 4 == 1]; J = len(js)
print(f"[{tag}] K={K} J={J} xc={xc:.1f}", flush=True)
t0 = time.time()
rowsum = np.zeros(J, dtype=np.int64)       # sum_k (N/k)
for i, k in enumerate(ks):
    rowsum += jacobi_col(int(k), js, spf).astype(np.int64)
    if i % 2000 == 0: print(i, round(time.time() - t0), flush=True)
c = rowsum / K
# square-shift part: k = N +- m^2 in the band and in ks (k = 1 mod 4 squarefree): count per N
ks_set = np.zeros(kmax + 2, dtype=bool); ks_set[ks] = True
csq = np.zeros(J, dtype=np.int64)
mmax = int((kmax - x1) ** 0.5) + 2
for m in range(1, mmax + 1):
    for s in (1, -1):
        kk = js + s * m * m
        ok = (kk >= kmin) & (kk <= kmax)
        csq[ok] += ks_set[kk[ok]]
csq = csq / K
# classes
smallest = np.array([int(spf[int(j)]) for j in js])
isp = np.array([isprime(int(j)) for j in js])
def second_factor_big(j):
    q = int(spf[j]); r = j // q
    return q > 499 and r > 1 and (isprime(r) and r > 499)
semi = np.array([(not isp[i]) and second_factor_big(int(j)) for i, j in enumerate(js)])
np.savez_compressed(f"permean_{tag}.npz", js=js, c=c, csq=csq, smallest=smallest, isp=isp, semi=semi, K=K, ks=ks)
P = isp.sum()
print(f"[{tag}] P={P} K={K}")
print(f"all N:    n={J:6d} mean c={c.mean():.5f} csq={csq.mean():.5f} rest={(c-csq).mean():.5f}")
for z in (7, 13, 71, 199, 499):
    m = smallest > z
    print(f"sieved z={z:3d}: n={m.sum():6d} mean c={c[m].mean():.5f} csq={csq[m].mean():.5f} rest={(c-csq)[m].mean():.5f}   delta*E[S]={P/m.sum()*c[m].sum():.2f}")
print(f"primes:   n={P:6d} mean c={c[isp].mean():.5f} csq={csq[isp].mean():.5f} rest={(c-csq)[isp].mean():.5f}   E[S]={c[isp].sum():.2f}")
print(f"semiprimes (both > 499): n={semi.sum():6d} mean c={c[semi].mean():.5f} csq={csq[semi].mean():.5f} rest={(c-csq)[semi].mean():.5f}")
m = (smallest > 499) & (~isp) & (~semi)
print(f"other survivors z=499: n={m.sum():6d} mean c={c[m].mean() if m.sum() else 0:.5f}")
print("done", round(time.time() - t0))
