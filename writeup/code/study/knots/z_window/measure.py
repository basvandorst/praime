# Direct measurement: per modulus k (odd squarefree, k/x_c in [0.95, 1.05]) the Legendre column over all j = 1 mod 4 and all
# primes p = 1 mod 4 below 4.2 x_c, then window sums for W_a(k) (symmetric about k) and L = [0, 4k).
# Stores per k: prime sums per 16 groups, prime counts per group, integer and sieved sums, counts, actual family counts B, N,
# folded Goldbach counts C, and the number of symbol mismatches of the deterministic family rule.
import numpy as np, math, sys, time
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree, legendre_table, sieve_mask
from sympy import primerange
XC = 350000; A = [0.1, 0.2, 0.3, 0.5, 1.0, 1.5, 2.0]; NW = len(A) + 1; zs = [2, 3, 5, 7]; NG = 16
stride = int(sys.argv[1]) if len(sys.argv) > 1 else 1
top = int(4.2 * XC) + 20
spf = spf_sieve(int(1.06 * XC) + 2)
ks = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)[::stride]
js = np.arange(1, top, 4, dtype=np.int64)                      # j = 1 mod 4, index (j-1)/4
masks = {z: sieve_mask(js, z) for z in zs}
primes = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64); NP = len(primes)
isp = np.zeros(top + 1, dtype=bool); isp[primes] = True
grp = np.arange(NP) % NG
def jac(k, arr):
    v = np.ones(len(arr), dtype=np.int8)
    for q in factor(int(k), spf): v = v * legendre_table(q)[arr % q]
    return v
def bounds(k, w):
    if w == NW - 1: return 0, 4 * k
    a = A[w]; return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
nk = len(ks)
Sp = np.zeros((nk, NW, NG)); Pg = np.zeros((nk, NW, NG)); Si = np.zeros((nk, NW, len(zs))); Mi = np.zeros((nk, NW, len(zs)))
Bf = np.zeros((nk, NW)); Nf = np.zeros((nk, NW)); Cg = np.zeros((nk, NW)); mism = np.zeros(nk)
t0 = time.time()
for i, k in enumerate(ks):
    k = int(k)
    col = jac(k, js).astype(np.int64)
    cums = [np.concatenate([[0], np.cumsum(col * masks[z])]) for z in zs]
    cntm = [np.concatenate([[0], np.cumsum(masks[z].astype(np.int64))]) for z in zs]
    cp = jac(k, primes).astype(np.int64)
    cpg = np.zeros((NG, NP + 1), dtype=np.int64); cng = np.zeros((NG, NP + 1), dtype=np.int64)
    for g_ in range(NG):
        sel = (grp == g_)
        cpg[g_, 1:] = np.cumsum(cp * sel); cng[g_, 1:] = np.cumsum(sel.astype(np.int64))
    # family rule: centred residue of p mod k is +-m^2
    r = (primes - k) % k; r = np.where(r > k // 2, r - k, r)
    ar = np.abs(r); m = np.round(np.sqrt(ar)).astype(np.int64); fam = (m * m == ar) & (ar > 0)
    sgn = np.where(r > 0, 1, (1 if k % 4 == 1 else -1))
    mism[i] = int(((cp != sgn) & fam).sum())
    famS = np.concatenate([[0], np.cumsum((fam * sgn).astype(np.int64))]); famN = np.concatenate([[0], np.cumsum(fam.astype(np.int64))])
    partner = 2 * k - primes; okp = (partner >= 5) & (partner <= top); pp = np.where(okp, isp[np.clip(partner, 0, top)], False)
    for w in range(NW):
        x1, x2 = bounds(k, w)
        i1 = (max(x1, 1) + 2) // 4 if x1 > 1 else 0; i2 = (x2 + 2) // 4         # js index range: j = 1 + 4 idx in [x1, x2)
        i1 = int(np.searchsorted(js, x1)); i2 = int(np.searchsorted(js, x2))
        for zi in range(len(zs)):
            Si[i, w, zi] = cums[zi][i2] - cums[zi][i1]; Mi[i, w, zi] = cntm[zi][i2] - cntm[zi][i1]
        p1 = int(np.searchsorted(primes, x1)); p2 = int(np.searchsorted(primes, x2))
        Sp[i, w] = cpg[:, p2] - cpg[:, p1]; Pg[i, w] = cng[:, p2] - cng[:, p1]
        Bf[i, w] = famS[p2] - famS[p1]; Nf[i, w] = famN[p2] - famN[p1]
        inw = np.zeros(NP, dtype=bool); inw[p1:p2] = True
        Cg[i, w] = int((inw & pp & (partner >= x1) & (partner < x2)).sum())
    if i % 1000 == 0: print(f"k {i}/{nk} t={time.time()-t0:.0f}s", flush=True)
np.savez_compressed(f"meas_s{stride}.npz", ks=ks, Sp=Sp, Pg=Pg, Si=Si, Mi=Mi, Bf=Bf, Nf=Nf, Cg=Cg, mism=mism, A=np.array(A), zs=np.array(zs))
print("done", time.time() - t0, "mismatches total", mism.sum())
