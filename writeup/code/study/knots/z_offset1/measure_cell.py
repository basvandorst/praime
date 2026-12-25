# Measurement for a cell: own_sm on the sieved-integer reference at levels 7, 31, 113 (as ladder.py: delta E[S^2 - J_sm]/J with
# actual J per level) and on the primes ((1/P) E[S_sm^2 - P_sm]), both classes, six windows. Also writes P and the counts P_1, P_5
# (primes = 1 and 5 mod 8 per window) used as inputs by pairsum.py.  argv: XC tag
import numpy as np, math, sys, time, json
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree, legendre_table
from sympy import primerange
XC = int(sys.argv[1]); tag = sys.argv[2]
A = [0.1, 0.3, 0.5, 1.0, 2.0]; names = ["a%.1f" % a for a in A] + ["L"]; NW = 6
LEV = [7, 31, 113]; NL = 3
top = int(4.2 * XC) + 20
spf = spf_sieve(int(1.06 * XC) + 2)
ks_all = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)
core = np.arange(top + 1, dtype=np.int64)
for q in range(2, int(top ** 0.5) + 1):
    q2 = q * q
    while True:
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
lpf = np.zeros(top + 1, dtype=np.int64)
for q in primerange(2, top + 1): lpf[q::q] = q
smooth = (lpf[core] <= 7); smooth[0] = False
spf_grid = np.zeros(top + 1, dtype=np.int64)
for q in list(primerange(2, top + 1))[::-1]: spf_grid[q::q] = q
del core, lpf
grid = np.arange(1, top, 4, dtype=np.int64)
r = np.sqrt(grid).round().astype(np.int64); nonsq = (r * r != grid)
sp = spf_grid[grid]; sp[grid == 1] = 1
base = (sp > 7) & nonsq & (grid != 1)
bucket = np.searchsorted(np.array(LEV), sp, side='left'); bucket = np.where(base, bucket, -1)   # level l keeps bucket > l
pr = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
del spf_grid, sp
def jac(k, arr):
    v = np.ones(len(arr), dtype=np.int8)
    for q in factor(int(k), spf): v = v * legendre_table(q)[arr % q]
    return v
def bounds(k, w):
    if w == NW - 1: return 0, 4 * k
    a = A[w]; return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
out = {}; t0 = time.time()
for cls in (1, 3):
    ks = ks_all[ks_all % 4 == cls]; nk = len(ks)
    SS = np.zeros((nk, NW, NL)); JS = np.zeros((nk, NW, NL)); JJ = np.zeros((nk, NW, NL))
    Sp = np.zeros((nk, NW)); Cp = np.zeros((nk, NW)); P1 = np.zeros((nk, NW)); P5 = np.zeros((nk, NW)); Pn = np.zeros((nk, NW))
    for i, k in enumerate(ks):
        k = int(k)
        col = jac(k, grid).astype(np.float64); sm = smooth[np.abs(grid - k)]
        colp = jac(k, pr).astype(np.float64); smp = smooth[np.abs(pr - k)]
        for w in range(NW):
            x1, x2 = bounds(k, w)
            i1 = int(np.searchsorted(grid, x1)); i2 = int(np.searchsorted(grid, x2))
            b = bucket[i1:i2]; ok = b >= 0; bb = b[ok]
            cs = np.bincount(bb, weights=(col[i1:i2] * sm[i1:i2])[ok], minlength=NL + 1)
            js = np.bincount(bb, weights=sm[i1:i2][ok].astype(np.float64), minlength=NL + 1)
            jj = np.bincount(bb, minlength=NL + 1).astype(np.float64)
            for l in range(NL):
                SS[i, w, l] = cs[l + 1:].sum(); JS[i, w, l] = js[l + 1:].sum(); JJ[i, w, l] = jj[l + 1:].sum()
            p1 = int(np.searchsorted(pr, x1)); p2 = int(np.searchsorted(pr, x2))
            seg = pr[p1:p2]; Pn[i, w] = p2 - p1; P1[i, w] = (seg % 8 == 1).sum(); P5[i, w] = (seg % 8 == 5).sum()
            Sp[i, w] = (colp[p1:p2] * smp[p1:p2]).sum(); Cp[i, w] = smp[p1:p2].sum()
        if i % 2000 == 0: print(f"[cls {cls}] k {i}/{nk} t={time.time()-t0:.0f}s", flush=True)
    for w, name in enumerate(names):
        P = Pn[:, w].mean(); res = {"P": float(P), "P1": float(P1[:, w].mean()), "P5": float(P5[:, w].mean()), "nk": nk, "levels": LEV}
        res["J"] = JJ[:, w].mean(0).tolist()
        res["own_sm"] = [float((P / res["J"][l]) * np.mean(SS[:, w, l] ** 2 - JS[:, w, l]) / res["J"][l]) for l in range(NL)]
        vk = (Sp[:, w] ** 2 - Cp[:, w]) / P
        res["own_sm_prime"] = float(vk.mean()); res["own_sm_prime_se"] = float(vk.std() / math.sqrt(nk)); res["Psm"] = float(Cp[:, w].mean())
        # s.e. of the integer values from the k-spread (k's are correlated through shared elements: indicative only)
        res["own_sm_se"] = [float((P / res["J"][l]) * np.std(SS[:, w, l] ** 2 - JS[:, w, l]) / res["J"][l] / math.sqrt(nk)) for l in range(NL)]
        out[f"{name}|{cls}"] = res
        print(f"{name:5s}{cls}: P {P:.1f} P1 {res['P1']:.1f} P5 {res['P5']:.1f} | own_sm z=7,31,113: " + " ".join(f"{v:.4f}" for v in res["own_sm"]) + f" | prime {res['own_sm_prime']:.4f} (se {res['own_sm_prime_se']:.4f})", flush=True)
json.dump(out, open(f"meas_{tag}.json", "w"), indent=1)
print("done", round(time.time() - t0))
