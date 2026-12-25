# Exact Farey-block convergence of the even-class remainder R, with MEASURED amplitudes (FFT per k).
# Per modulus k: a(m) = chi_k(m) X(m) for m = 1..(k-1)/2;  off_k = f * (A_all^2 - sum a^2), f = 4/(kP)  (Parseval, exact).
# Major set M(V,T) = union of arcs m v = u k + t, v <= V, |t| <= T, each m assigned to the arc of smallest v claiming it.
# MM(V,T) = f (A_M^2 - sum_M a^2);  Mm = 2 f A_M (A_all - A_M);  mm = f ((A_all-A_M)^2 - sum_minor a^2);  off = MM + Mm + mm exactly.
# Per-denominator group (v,v') with measured amplitudes: f A_v A_v' (x2 if v != v') minus the diagonal for v = v'.
# argv: x1 x2 nk seed tag
import numpy as np, math, sys, time, json
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/z_primedual')
from sympy import primerange
from common import spf_sieve, odd_squarefree, jacobi_col
x1, x2, nk, seed, tag = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
cls = 1
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
isp = np.zeros(x2 + 1, dtype=bool); isp[primes] = True
spf = spf_sieve(int(1.1 * xc) + 2)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf); pool = ks[ks % 4 == cls]
rng = np.random.default_rng(seed); nk = min(nk, len(pool)); kk = np.sort(rng.choice(pool, nk, replace=False))
VS = [4, 6, 8, 12, 16, 24, 32, 48, 64]; TS = [50, 100, 200, 400, 800]
VMAX, TMAX = max(VS), max(TS)
arcs = [(u, v) for v in range(1, VMAX + 1) for u in range(0, v // 2 + 1) if math.gcd(u, v) == 1 and 2 * u <= v]
t0 = time.time()
res = {f"{V}_{T}": [] for V in VS for T in TS}; offs = []; diags = []; Vks = []; Gs = []; comp24 = []; comp12 = []; cross24 = []; cross12 = []
grp = {}  # (v,v') -> list over k, at V=24,T=400 and V=64,T=800
grp2 = {}
pv = {V: [] for V in VS}  # contribution of denominators <= V at T=400 (cumulative) -> per-v increments later
for k in kk:
    k = int(k); half = (k - 1) // 2
    cnt = np.bincount(primes % k, minlength=k).astype(np.float64)
    W = np.conj(np.fft.fft(cnt)); X = W.real[1:half + 1]
    chi = jacobi_col(k, np.arange(1, half + 1, dtype=np.int64), spf).astype(np.float64)
    a = chi * X; a2 = a * a
    S = int(jacobi_col(k, primes, spf).astype(np.int64).sum())
    C = int(isp[(2 * k - primes)[((2 * k - primes) >= x1) & ((2 * k - primes) < x2)]].sum())
    Vk = (S * S - P) / P; diag = (C - 2 * P * P / k) / P; off = Vk - diag
    f = 4.0 / (k * P); Aall = a.sum()
    G = f * float((X[chi == 0] ** 2).sum())   # diagonal terms at gcd(m,k) > 1 (chi = 0): part of Parseval's 1 + diag, absent from sum a^2
    assert abs(f * (Aall * Aall - a2.sum()) - G - off) < 1e-6 * max(1, abs(off)), (f * (Aall * Aall - a2.sum()) - G, off)
    Gs.append(G)
    # assignment of m to arcs: arc index per m (0 = none), |t| per m
    owner_v = np.zeros(half + 1, dtype=np.int32); owner_t = np.full(half + 1, 10 ** 9, dtype=np.int64)
    for (u, v) in arcs:
        lo = u * k - TMAX; hi = u * k + TMAX
        mlo = -((-lo) // v); mhi = hi // v
        mm = np.arange(max(mlo, 1), min(mhi, half) + 1, dtype=np.int64)
        if len(mm) == 0: continue
        tt = np.abs(mm * v - u * k)
        free = owner_v[mm] == 0
        owner_v[mm[free]] = v; owner_t[mm[free]] = tt[free]
    ov = owner_v[1:]; ot = owner_t[1:]
    for V in VS:
        for T in TS:
            sel = (ov > 0) & (ov <= V) & (ot <= T)
            AM = a[sel].sum(); sM = a2[sel].sum()
            MM = f * (AM * AM - sM); Mm = 2 * f * AM * (Aall - AM); mm_ = f * ((Aall - AM) ** 2 - (a2.sum() - sM)) - G   # mm_ includes -G so that MM+Mm+mm_ = off = R
            res[f"{V}_{T}"].append([MM, Mm, mm_, int(sel.sum())])
    # groups at (24,400) and (64,800)
    for (VV, TT, store) in ((24, 400, grp), (64, 800, grp2)):
        Av = {}; sv = {}
        for v in range(1, VV + 1):
            sel = (ov == v) & (ot <= TT)
            if sel.any(): Av[v] = a[sel].sum(); sv[v] = a2[sel].sum()
        for v in Av:
            for vp in Av:
                if vp < v: continue
                val = f * Av[v] * Av[vp] * (2 if vp != v else 1) - (f * sv[v] if vp == v else 0.0)
                store.setdefault((v, vp), []).append(val)
    offs.append(off); diags.append(diag); Vks.append(Vk)
    r24 = res["24_400"][-1]; r12 = res["12_400"][-1]
    comp24.append(off - r24[0]); comp12.append(off - r12[0]); cross24.append(r24[1] + r24[2] + G); cross12.append(r12[1] + r12[2] + G)
offs = np.array(offs); se = lambda x: np.std(x) / math.sqrt(len(x))
out = {"cell": [x1, x2], "P": P, "nk": nk, "G": [float(np.mean(Gs)), float(se(np.array(Gs)))], "R": [float(offs.mean()), float(se(offs))], "V1": [float(np.mean(Vks)), float(se(np.array(Vks)))], "diag": float(np.mean(diags)), "table": {}, "groups24": {}, "groups64": {}}
print(f"cell [{x1},{x2}) class 1 nk={nk} P={P}: V_1 = {np.mean(Vks):+.4f}, diag = {np.mean(diags):+.4f}, R = off = {offs.mean():+.4f} ± {se(offs):.4f}, G (gcd>1 diagonal) = {np.mean(Gs):+.4f} ± {se(np.array(Gs)):.4f}  t={time.time()-t0:.0f}s")
print("   (mm column includes -G; MM + Mm + mm = R exactly)")
for nm, arr in (("R - MM(12,400)", comp12), ("R - MM(24,400)", comp24), ("cross(12,400) = Mm + mm_raw", cross12), ("cross(24,400) = Mm + mm_raw", cross24)):
    arr = np.array(arr); print(f"   {nm}: {arr.mean():+.4f} ± {se(arr):.4f}"); out[nm] = [float(arr.mean()), float(se(arr))]
print("   V    T |   MM     ±   |  Mm    |  mm    | R-MM   | npts")
for V in VS:
    for T in TS:
        r = np.array(res[f"{V}_{T}"]); m = r.mean(0)
        out["table"][f"{V}_{T}"] = [float(m[0]), float(se(r[:, 0])), float(m[1]), float(se(r[:, 1])), float(m[2]), float(se(r[:, 2])), float(m[3])]
        print(f"  {V:3d} {T:4d} | {m[0]:+.4f} {se(r[:,0]):.4f} | {m[1]:+.4f} | {m[2]:+.4f} | {offs.mean()-m[0]:+.4f} | {m[3]:.0f}")
for name, store in (("groups24", grp), ("groups64", grp2)):
    out[name] = {f"{a}_{b}": [float(np.mean(v)), float(se(np.array(v)))] for (a, b), v in store.items()}
    # per-denominator marginal: contribution of all pairs involving max(v,v') = w  (cumulative-in-V increments)
    byw = {}
    for (a_, b_), v in store.items(): byw[b_] = byw.get(b_, 0.0) + float(np.mean(v))
    print(f"  {name}: increment of the block when the largest denominator w is added:")
    print("   " + "; ".join(f"w={w}: {byw[w]:+.4f}" for w in sorted(byw)))
    out[name + "_byw"] = {str(w): byw[w] for w in byw}
    big = sorted(store.items(), key=lambda kv: -abs(np.mean(kv[1])))[:24]
    print("   largest groups: " + "; ".join(f"({a_},{b_}) {np.mean(v):+.4f}" for (a_, b_), v in big))
json.dump(out, open(f"minor_{tag}.json", "w"), indent=1)
