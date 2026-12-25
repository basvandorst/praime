# Sieve ladder of the thinned smooth-rough cross term: reference = integers j = 1 mod 4 coprime to all primes <= z, squares removed;
# X_z = (2/P) delta_z^2 E_k[S_sm^(z) S_ro^(z)], delta_z = P/J_z.  z = 7 is the Z1 baseline of 10i/z_zero; the primes are z -> sqrt(top).
# No prime symbol is used (P = prime count per window from z_zero/P_{tag}.json).  argv: XC tag
import numpy as np, math, sys, time, json
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree, legendre_table
from sympy import primerange
XC = int(sys.argv[1]); tag = sys.argv[2]
A = [0.1, 0.3, 0.5, 1.0, 2.0]; names = ["a%.1f" % a for a in A] + ["L"]; NW = 6
LEV = [7, 11, 13, 17, 19, 23, 31, 43, 59, 79, 113, 199, 499]; NL = len(LEV)
import os
Pj = json.load(open(f"P_{tag}.json" if os.path.exists(f"P_{tag}.json") else f"/home/bas/praime/writeup/code/study/knots/z_zero/P_{tag}.json"))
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
lpf = np.zeros(nmax + 1, dtype=np.int64)
for q in primerange(2, nmax + 1): lpf[q::q] = q
smooth = (lpf[core] <= 7); smooth[0] = False
spf_grid = np.zeros(nmax + 1, dtype=np.int64)  # smallest prime factor for the level masks
for q in list(primerange(2, nmax + 1))[::-1]: spf_grid[q::q] = q
del lpf, core
grid = np.arange(1, top, 4, dtype=np.int64); NE = len(grid)
r = np.sqrt(grid).round().astype(np.int64); nonsq = (r * r != grid)
sp = spf_grid[grid]; sp[grid == 1] = 1
# bucket: elements of the level-7 sieved set (spf > 7, non-square, n > 1) grouped by which level removes them:
# bucket b = number of levels z in LEV with z < spf(n)  (b = NL for spf > 499); level l keeps buckets b > l.
base = (sp > 7) & nonsq & (grid != 1)
bucket = np.searchsorted(np.array(LEV), sp, side='left')  # spf > LEV[l] for l < bucket
bucket = np.where(base, bucket, -1)
Jb = np.bincount(bucket[base], minlength=NL + 1)
def levelsums(v):  # v: bucket sums (length NL+1) -> per level l: sum of buckets > l
    c = np.cumsum(v[::-1])[::-1]
    return c[1:NL + 1]
def jac(k, arr):
    v = np.ones(len(arr), dtype=np.int8)
    for q in factor(int(k), spf): v = v * legendre_table(q)[arr % q]
    return v
def bounds(k, w):
    if w == NW - 1: return 0, 4 * k
    a = A[w]; return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
t0 = time.time()
out = {}
for cls in (1, 3):
    ks = ks_all[ks_all % 4 == cls]; nk = len(ks)
    SS = np.zeros((nk, NW, NL)); SR = np.zeros((nk, NW, NL)); JJ = np.zeros((nk, NW, NL)); JS = np.zeros((nk, NW, NL)); JR = np.zeros((nk, NW, NL))
    for i, k in enumerate(ks):
        k = int(k)
        col = jac(k, grid).astype(np.float64)
        sm = smooth[np.abs(grid - k)]
        csm = col * sm; cro = col * (~sm)
        for w in range(NW):
            x1, x2 = bounds(k, w)
            i1 = int(np.searchsorted(grid, x1)); i2 = int(np.searchsorted(grid, x2))
            b = bucket[i1:i2]; ok = b >= 0; bb = b[ok]
            SS[i, w] = levelsums(np.bincount(bb, weights=csm[i1:i2][ok], minlength=NL + 1))
            SR[i, w] = levelsums(np.bincount(bb, weights=cro[i1:i2][ok], minlength=NL + 1))
            JJ[i, w] = levelsums(np.bincount(bb, minlength=NL + 1).astype(np.float64))
            JS[i, w] = levelsums(np.bincount(bb, weights=sm[i1:i2][ok].astype(np.float64), minlength=NL + 1)); JR[i, w] = JJ[i, w] - JS[i, w]
        if i % 2000 == 0: print(f"[{tag} cls{cls}] k {i}/{nk} t={time.time()-t0:.0f}s", flush=True)
    for w, name in enumerate(names):
        P = Pj[f"{name}|{cls}"]["P"]
        J = JJ[:, w].mean(0); d = P / J
        prod = SS[:, w] * SR[:, w]
        X = (2.0 / P) * d ** 2 * prod.mean(0); Xse = (2.0 / P) * d ** 2 * prod.std(0) / math.sqrt(nk)
        own_sm = d * (SS[:, w] ** 2 - JS[:, w]).mean(0) / J; own_ro = d * (SR[:, w] ** 2 - JR[:, w]).mean(0) / J
        Stot = SS[:, w] + SR[:, w]; Vz = (Stot ** 2 - JJ[:, w]); V = d * Vz.mean(0) / J; Vse = d * Vz.std(0) / math.sqrt(nk) / J
        out[f"{name}|{cls}"] = dict(nk=nk, P=P, levels=LEV, J=J.tolist(), delta=d.tolist(), X=X.tolist(), X_se=Xse.tolist(),
                                   own_sm=own_sm.tolist(), own_ro=own_ro.tolist(), V=V.tolist(), V_se=Vse.tolist(),
                                   ESsm=(d * SS[:, w].mean(0)).tolist(), ESro=(d * SR[:, w].mean(0)).tolist())
json.dump(out, open(f"ladder_{tag}.json", "w"), indent=1)
print("levels", LEV)
for cls in (1, 3):
    for name in names:
        r_ = out[f"{name}|{cls}"]
        print(f"{name:6s}{cls} X_z: " + " ".join(f"{x:+.4f}" for x in r_["X"]) + f"  (se {r_['X_se'][0]:.4f})")
        print(f"{name:6s}{cls} V_z: " + " ".join(f"{x:+.4f}" for x in r_["V"]) + f"  (se {r_['V_se'][-1]:.4f})")
        print(f"{name:6s}{cls} osm: " + " ".join(f"{x:+.4f}" for x in r_["own_sm"]))
        print(f"{name:6s}{cls} oro: " + " ".join(f"{x:+.4f}" for x in r_["own_ro"]))
print("done", round(time.time() - t0))
