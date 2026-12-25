# Decomposition of the rough own term and the cross term by core structure, on the sieved integers (levels 7, 31, 113, 499)
# or on the primes = 1 mod 4 (mode prime).  For each k (odd squarefree in [0.95, 1.05] x_c, subsampled by stride) and window:
#   S_sm, S_ro, J_sm, J_ro (sums of (n/k) over elements with 7-smooth / rough core of |n - k|),
#   D_sm, D_ro = sum over cores c of (S_c^2 - J_c): the same-core pair mass (smooth cores / rough cores),
#   CR_q = 2 sum_{c0 rough} S_{c0} S_{q c0}  (rough-rough pairs whose cores differ by exactly the prime q),
#   CX_q = 2 sum_{c0 smooth} S_{c0} S_{q c0} (smooth-rough pairs with cores (c0, q c0)), q = 11 ... 199.
# Normalisation as in z_paircorr/ladder.py: own = delta E[S^2 - J]/J with delta = P/J, X = (2/P) delta^2 E[S_sm S_ro];
# the pieces D, C are reported in the same units (delta E[.]/J).  argv: XC stride mode tag  (mode = levels | prime)
import numpy as np, math, sys, time, json
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree, legendre_table
from sympy import primerange
XC = int(sys.argv[1]); stride = int(sys.argv[2]); mode = sys.argv[3]; tag = sys.argv[4]
A = [0.3, 1.0, 2.0]; names = ["a%.1f" % a for a in A] + ["L"]; NW = 4
LEV = [7, 31, 113, 499] if mode == "levels" else ["prime"]; NL = len(LEV)
QC = [q for q in primerange(11, 200)]; NQ = len(QC)
top = int(4.2 * XC) + 20
spf = spf_sieve(int(1.06 * XC) + 2)
ks = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)[::stride]
t0 = time.time()
core = np.arange(top + 1, dtype=np.int64)
for q in range(2, int(top ** 0.5) + 1):
    q2 = q * q
    while True:
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
core[0] = 0
lpf = np.zeros(top + 1, dtype=np.int64)
for q in primerange(2, top + 1): lpf[q::q] = q
issm = (lpf <= 7); issm[0] = False          # issm[c]: the core c is 7-smooth
if mode == "levels":
    spf_grid = np.zeros(top + 1, dtype=np.int64)
    for q in list(primerange(2, top + 1))[::-1]: spf_grid[q::q] = q
    grid = np.arange(1, top, 4, dtype=np.int64)
    r = np.sqrt(grid).round().astype(np.int64); nonsq = (r * r != grid)
    sp = spf_grid[grid]; sp[grid == 1] = 1
    base = (sp > 7) & nonsq & (grid != 1)
    bucket = np.searchsorted(np.array(LEV), sp, side='left'); bucket = np.where(base, bucket, -1)
    del spf_grid, sp, r, nonsq
else:
    grid = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
    bucket = np.ones(len(grid), dtype=np.int64)
del lpf
print(f"setup {time.time()-t0:.0f}s, nk {len(ks)}, NE {len(grid)}", flush=True)
def jac(k, arr):
    v = np.ones(len(arr), dtype=np.int8)
    for q in factor(int(k), spf): v = v * legendre_table(q)[arr % q]
    return v
def bounds(k, w):
    if w == NW - 1: return 0, 4 * k
    a = A[w]; return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
out = {}
for cls in (1, 3):
    kk = ks[ks % 4 == cls]; nk = len(kk)
    Ssm = np.zeros((nk, NW, NL)); Sro = np.zeros((nk, NW, NL)); Jsm = np.zeros((nk, NW, NL)); Jro = np.zeros((nk, NW, NL))
    Dsm = np.zeros((nk, NW, NL)); Dro = np.zeros((nk, NW, NL)); CR = np.zeros((nk, NW, NL, NQ)); CX = np.zeros((nk, NW, NL, NQ))
    for i, k in enumerate(kk):
        k = int(k)
        iL = int(np.searchsorted(grid, 4 * k))
        g = grid[:iL]; chi = jac(k, g).astype(np.float64); b = bucket[:iL]
        ad = np.abs(g - k); c = core[ad]; csm = issm[c]
        for w in range(NW):
            x1, x2 = bounds(k, w)
            i1 = int(np.searchsorted(g, x1)); i2 = int(np.searchsorted(g, x2))
            bw = b[i1:i2]; cw = c[i1:i2]; chw = chi[i1:i2]; smw = csm[i1:i2]
            M = int(cw.max()) + 1
            for l in range(NL):
                mask = (bw > l) & (cw > 0) if mode == "levels" else (cw > 0)
                cc = cw[mask]; ch = chw[mask]; sm = smw[mask]
                Ssm[i, w, l] = ch[sm].sum(); Sro[i, w, l] = ch[~sm].sum(); Jsm[i, w, l] = sm.sum(); Jro[i, w, l] = (~sm).sum()
                Sc = np.bincount(cc, weights=ch, minlength=M); Jc = np.bincount(cc, minlength=M).astype(np.float64)
                sq = Sc * Sc - Jc; smc = issm[:M]
                Dsm[i, w, l] = sq[smc].sum(); Dro[i, w, l] = sq[~smc].sum()
                for j, q in enumerate(QC):
                    c0 = np.arange(1, (M - 1) // q + 1, dtype=np.int64)
                    prod = Sc[c0] * Sc[q * c0]
                    s0 = smc[c0]
                    CX[i, w, l, j] = 2.0 * prod[s0].sum(); CR[i, w, l, j] = 2.0 * prod[~s0].sum()
        if i % 200 == 0: print(f"[{tag} {mode} cls{cls}] k {i}/{nk} t={time.time()-t0:.0f}s", flush=True)
    for w, name in enumerate(names):
        res = {"nk": nk, "levels": LEV, "QC": QC}
        J = (Jsm[:, w] + Jro[:, w]).mean(0)
        res["J"] = J.tolist(); res["Jsm"] = Jsm[:, w].mean(0).tolist(); res["Jro"] = Jro[:, w].mean(0).tolist()
        # raw k-means (unnormalised): E[S_sm^2 - J_sm], E[S_ro^2 - J_ro], 2E[S_sm S_ro], E[D], E[C_q]
        res["E_osm"] = (Ssm[:, w] ** 2 - Jsm[:, w]).mean(0).tolist()
        res["E_oro"] = (Sro[:, w] ** 2 - Jro[:, w]).mean(0).tolist()
        res["E_oro_se"] = ((Sro[:, w] ** 2 - Jro[:, w]).std(0) / math.sqrt(nk)).tolist()
        res["E_X"] = (2 * Ssm[:, w] * Sro[:, w]).mean(0).tolist()
        res["E_X_se"] = ((2 * Ssm[:, w] * Sro[:, w]).std(0) / math.sqrt(nk)).tolist()
        res["E_Dsm"] = Dsm[:, w].mean(0).tolist(); res["E_Dro"] = Dro[:, w].mean(0).tolist()
        res["E_Dro_se"] = (Dro[:, w].std(0) / math.sqrt(nk)).tolist()
        res["E_CR"] = CR[:, w].mean(0).tolist(); res["E_CX"] = CX[:, w].mean(0).tolist()
        res["E_CR_se"] = (CR[:, w].std(0) / math.sqrt(nk)).tolist(); res["E_CX_se"] = (CX[:, w].std(0) / math.sqrt(nk)).tolist()
        res["E_Ssm"] = Ssm[:, w].mean(0).tolist(); res["E_Sro"] = Sro[:, w].mean(0).tolist()
        out[f"{name}|{cls}"] = res
        print(f"{name:5s}{cls}: J {J.round(0).tolist()} E_oro {np.round(res['E_oro'],1).tolist()} E_X {np.round(res['E_X'],1).tolist()} E_Dro {np.round(res['E_Dro'],1).tolist()}", flush=True)
json.dump(out, open(f"decomp_{tag}_{mode}.json", "w"), indent=1)
print("done", round(time.time() - t0))
