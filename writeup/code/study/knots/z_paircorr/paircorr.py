# Hardy-Littlewood pair-correlation prediction of the primes' smooth-rough cross term X = 2E[S_sm S_ro]/P
# from the sieved-integer reference alone (no prime symbol):  X_pred = (2/P) E_k sum_{n sm, n' ro} (n/k)(n'/k) d(n) d(n') S_rel(n - n'),
# with S_rel(h) = C prod_{q | h, q > 7} (q-1)/(q-2), C = prod_{q > 7} (1 - 1/(q-1)^2)  (sieve level 7 cancels exactly),
# d(n) = min(1, c/ln n) normalised to the prime count P of the window (PNT density), squares removed (as Z1).
# Thinning baseline: X_thin = (2/P) E_k (sum a_sm)(sum a_ro)  (S_rel -> 1).  Excess = X_pred - X_thin.
# argv: XC stride tag [windows]
import numpy as np, math, sys, time, json
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree, legendre_table
from sympy import primerange
XC = int(sys.argv[1]); stride = int(sys.argv[2]); tag = sys.argv[3]
A = [0.1, 0.3, 0.5, 1.0, 2.0]; names = ["a%.1f" % a for a in A] + ["L"]; NW = 6
Pj = json.load(open(f"/home/bas/praime/writeup/code/study/knots/z_zero/P_{tag}.json"))
top = int(4.2 * XC) + 20
spf = spf_sieve(int(1.06 * XC) + 2)
ks_all = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)
# shift-core smoothness table (as measure2.py)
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
del lpf, core
# grid n = 1 + 4 i
grid = np.arange(1, top, 4, dtype=np.int64); NE = len(grid)
siev = np.ones(NE, dtype=bool)
for q in (3, 5, 7): siev &= (grid % q != 0)
r = np.sqrt(grid).round().astype(np.int64); siev &= (r * r != grid)
logn = np.log(np.maximum(grid, 3)).astype(np.float64)
# HL relative singular series over d = h/4, d up to dmax
dmax = int(1.06 * XC) + 5
g = np.ones(dmax + 1, dtype=np.float64)
for q in primerange(11, dmax + 1): g[q::q] *= (q - 1.0) / (q - 2.0)
# constant C = prod_{q>7} (1 - 1/(q-1)^2)
Q = 20_000_000
sv = np.ones(Q + 1, dtype=bool); sv[:2] = False
for q in range(2, int(Q ** 0.5) + 1):
    if sv[q]: sv[q * q::q] = False
pr = np.nonzero(sv)[0]; pr = pr[pr > 7]; del sv
C = float(np.exp(np.sum(np.log1p(-1.0 / (pr - 1.0) ** 2)))) * math.exp(-1.0 / (Q * math.log(Q)))  # tail ~ int dq/(q^2 ln q)
print("C =", C, "g[11]=", g[11], flush=True)
def jac(k, arr):
    v = np.ones(len(arr), dtype=np.int8)
    for q in factor(int(k), spf): v = v * legendre_table(q)[arr % q]
    return v
def bounds(k, w):
    if w == NW - 1: return 0, 4 * k
    a = A[w]; return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
res = {}
t0 = time.time()
for cls in (1, 3):
    ks = ks_all[ks_all % 4 == cls][::stride]; nk = len(ks)
    acc = {name: {"pred": [], "thin": [], "pred_c": [], "thin_c": [], "ssm": [], "sro": []} for name in names}
    for i, k in enumerate(ks):
        k = int(k)
        col = jac(k, grid).astype(np.float64)
        sm = smooth[np.abs(grid - k)]
        for w, name in enumerate(names):
            x1, x2 = bounds(k, w)
            i1 = int(np.searchsorted(grid, x1)); i2 = int(np.searchsorted(grid, x2)); L = i2 - i1
            P = Pj[f"{name}|{cls}"]["P"]
            sv_ = siev[i1:i2]; c_ = col[i1:i2]; s_ = sm[i1:i2]; ln = logn[i1:i2]
            J = sv_.sum()
            # PNT-varying density: d(n) = min(1, c/ln n) with sum over sieved = P
            inv = 1.0 / ln
            lo, hi = 0.0, 10.0 * P / inv[sv_].sum()
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if np.minimum(1.0, mid * inv)[sv_].sum() < P: lo = mid
                else: hi = mid
            dn = np.minimum(1.0, 0.5 * (lo + hi) * inv) * sv_
            dc = np.full(L, P / J) * sv_
            for dd, pk, tk in ((dn, "pred", "thin"), (dc, "pred_c", "thin_c")):
                a_sm = c_ * s_ * dd; a_ro = c_ * (~s_) * dd
                n2 = 1 << int(math.ceil(math.log2(2 * L)))
                F1 = np.fft.rfft(a_sm, n2); F2 = np.fft.rfft(a_ro, n2)
                R = np.fft.irfft(F1 * np.conj(F2), n2)  # R[d] = sum_i a_sm[i] a_ro[i-d], d mod n2
                Rp = R[:L]; Rm = R[n2 - L + 1:][::-1]  # d = 0..L-1 and d = -1..-(L-1)
                dpos = np.arange(L); dneg = np.arange(1, L)
                wgt_p = C * g[dpos]; wgt_p[0] = 0.0  # d = 0 never occurs (sm != ro)
                wgt_m = C * g[dneg]
                xp = (2.0 / P) * (np.dot(Rp, wgt_p) + np.dot(Rm, wgt_m))
                xt = (2.0 / P) * (a_sm.sum() * a_ro.sum())
                acc[name][pk].append(xp); acc[name][tk].append(xt)
            acc[name]["ssm"].append((c_ * s_ * dn).sum()); acc[name]["sro"].append((c_ * (~s_) * dn).sum())
        if i % 50 == 0: print(f"[{tag} cls{cls}] k {i}/{nk} t={time.time()-t0:.0f}s", flush=True)
    for name in names:
        d_ = {kk: np.array(v) for kk, v in acc[name].items()}
        ex = d_["pred"] - d_["thin"]; exc = d_["pred_c"] - d_["thin_c"]
        res[f"{name}|{cls}"] = dict(nk=nk, X_pred=float(d_["pred"].mean()), X_thin=float(d_["thin"].mean()),
                                   excess=float(ex.mean()), excess_se=float(ex.std() / math.sqrt(nk)),
                                   X_pred_c=float(d_["pred_c"].mean()), X_thin_c=float(d_["thin_c"].mean()),
                                   excess_c=float(exc.mean()), excess_c_se=float(exc.std() / math.sqrt(nk)),
                                   ESsm_pred=float(d_["ssm"].mean()), ESro_pred=float(d_["sro"].mean()))
json.dump(dict(C=C, res=res), open(f"pc_{tag}.json", "w"), indent=1)
print(f"{'win':6s}c | X_pred   X_thin   excess(se)      | const-delta: X_pred  X_thin  excess")
for cls in (1, 3):
    for name in names:
        r_ = res[f"{name}|{cls}"]
        print(f"{name:6s}{cls} | {r_['X_pred']:+.4f} {r_['X_thin']:+.4f} {r_['excess']:+.4f}({r_['excess_se']:.4f}) | {r_['X_pred_c']:+.4f} {r_['X_thin_c']:+.4f} {r_['excess_c']:+.4f}")
print("done", round(time.time() - t0))
