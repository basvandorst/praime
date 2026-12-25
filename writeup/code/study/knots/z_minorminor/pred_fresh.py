# Data-free prediction for the fresh cell: per registered modulus k the arc geometry (#major, #minor at (24,400) and (64,800)),
# the PNT-amplitude Parseval mass of the arcs Pi_maj^PNT, the HL Goldbach diagonal diag = E[C_k]/P - 2P/k, G = 1 - phi(k)/k.
# No Legendre symbol of a prime of the cell is computed; only P (the count) and the window enter.   argv: x1 x2 nk seed
import numpy as np, math, sys, time, json
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/z_primedual')
from sympy import primerange
from common import spf_sieve, odd_squarefree, factor
from pnt_block_lite import c4, wwin_factory
x1, x2, nk, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
xc = (x1 * x2) ** 0.5
P = sum(1 for p in primerange(x1, x2) if p % 4 == 1)
spf = spf_sieve(int(1.1 * xc) + 2)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf); pool = ks[ks % 4 == 1]
rng = np.random.default_rng(seed); kk = np.sort(rng.choice(pool, nk, replace=False)); np.save("kk_fresh.npy", kk)
SETS = [(24, 400), (64, 800)]; VMAX, TMAX = 64, 800
arcs = [(u, v) for v in range(1, VMAX + 1) for u in range(0, v // 2 + 1) if math.gcd(u, v) == 1 and 2 * u <= v]
wwin, _ = wwin_factory(float(x1), float(x2)); c4tab = {(u, v): c4(u, v) for (u, v) in arcs}; c4tab2 = {(u, v): c4((2 * u) % v if v > 1 else 0, v) for (u, v) in arcs}
C2 = 0.6601618158468696
xs = np.linspace(x1, x2, 20001); dx = xs[1] - xs[0]
def goldbach(k):
    s = 2 * C2
    for q in factor(int(k), spf): s *= (q - 1) / (q - 2)
    lo, hi = max(x1, 2 * k - x2), min(x2, 2 * k - x1)
    if hi <= lo: return 0.0
    m = (xs >= lo) & (xs < hi); x = xs[m]
    return s * float(np.sum(1.0 / (2 * np.log(x)) / np.log(2 * k - x)) * dx)
res = {f"{V}_{T}": {"nmaj": [], "nmin": [], "pi_maj_pnt": [], "D2_pnt": []} for (V, T) in SETS}; diags = []; Gs = []
t0 = time.time()
for k in kk:
    k = int(k); half = (k - 1) // 2
    owner_v = np.zeros(half + 1, dtype=np.int32); owner_t = np.full(half + 1, 10 ** 9, dtype=np.int64); owner_u = np.zeros(half + 1, dtype=np.int64)
    for (u, v) in arcs:
        lo = u * k - TMAX; hi = u * k + TMAX
        mlo = -((-lo) // v); mhi = hi // v
        m_ = np.arange(max(mlo, 1), min(mhi, half) + 1, dtype=np.int64)
        if len(m_) == 0: continue
        tt = m_ * v - u * k
        free = owner_v[m_] == 0
        owner_v[m_[free]] = v; owner_t[m_[free]] = tt[free]; owner_u[m_[free]] = u
    ov = owner_v[1:]; ot = owner_t[1:]; ou = owner_u[1:]
    f = 4.0 / (k * P)
    for (V, T) in SETS:
        major = (ov > 0) & (ov <= V) & (np.abs(ot) <= T)
        vv = ov[major]; uu = ou[major]; tt = ot[major]
        cc = np.array([c4tab[(int(u_), int(v_))] for u_, v_ in zip(uu, vv)])
        xp = (P * cc * wwin(tt / (vv * k))).real
        r = res[f"{V}_{T}"]; r["nmaj"].append(int(major.sum())); r["nmin"].append(int(half - major.sum())); r["pi_maj_pnt"].append(f * float((xp * xp).sum()))
        cc2 = np.array([c4tab2[(int(u_), int(v_))] for u_, v_ in zip(uu, vv)])
        r["D2_pnt"].append(0.5 * f * float((P * cc2 * wwin(2 * tt / (vv * k))).real.sum()))
    phi_over_k = 1.0
    for q in factor(k, spf): phi_over_k *= (1 - 1 / q)
    Gs.append(1 - phi_over_k); diags.append(goldbach(k) / P - 2 * P / k)
mean = lambda x: float(np.mean(x)); se = lambda x: float(np.std(x) / math.sqrt(len(x)))
out = {"cell": [x1, x2], "xc": xc, "P": P, "nk": int(nk), "seed": seed, "G_der": [mean(Gs), se(Gs)], "diag_HL": [mean(diags), se(diags)], "sets": {}}
for key, r in res.items():
    out["sets"][key] = {"two_nmaj_over_k": mean(2 * np.array(r["nmaj"]) / kk), "two_nmin_over_k": mean(2 * np.array(r["nmin"]) / kk),
                        "pi_maj_pnt": [mean(r["pi_maj_pnt"]), se(r["pi_maj_pnt"])], "D2_pnt": [mean(r["D2_pnt"]), se(r["D2_pnt"])]}
json.dump(out, open("pred_fresh_raw.json", "w"), indent=1)
print(json.dumps(out, indent=1)); print(f"t={time.time()-t0:.0f}s")
