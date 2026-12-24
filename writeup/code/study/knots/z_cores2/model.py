# Local Hardy-Littlewood model of the core pair terms vs the exact values. argv: tag
import numpy as np, math, sys, json
from sympy import primerange, factorint
tag = sys.argv[1]
d = np.load(f"sums_{tag}.npz"); ks = d["ks"]; Bg = d["Bg"]; ng = d["ng"]
primes = d["primes"]; grp = d["grp"]; cores = [int(c) for c in d["cores"]]; x1, x2 = int(d["x1"]), int(d["x2"])
NC, G, K = Bg.shape; NS = len(cores); N = len(primes)
Bk = Bg.sum(axis=1, dtype=np.int64).astype(np.float64); nk = ng.sum(axis=1, dtype=np.int64).astype(np.float64)   # (NC, K)
Pk = nk.sum(axis=0)
QMAX = 3000; QS = [q for q in primerange(3, QMAX)]
fac = {c: list(factorint(c).keys()) for c in cores}
def leg(a, q):
    a %= q
    if a == 0: return 0
    return 1 if pow(a, (q - 1) // 2, q) == 1 else -1
def Eq_product(c, s, cp, sp, cls):
    """prod over odd q of the family average of symbol x local factors; cls = k mod 4."""
    tot = 1.0
    for q in QS:
        p1 = q / (q + 1.0); sig = 1 if cls == 1 else leg(-1, q)
        dc, dcp = c % q == 0, cp % q == 0
        if not dc and not dcp:
            tot *= 1 + p1 * leg(s * sp * c * cp, q) / (q - 1.0) ** 2
        elif dc and dcp:
            tot *= p1 * (q / (q - 1.0)) ** 2
        elif dc:
            tot *= -sig * p1 * q * leg(-sp * cp, q) / (q - 1.0) ** 2
        else:
            tot *= -sig * p1 * q * leg(-s * c, q) / (q - 1.0) ** 2
    return tot
res = {}
for cls in (1, 3):
    m = ks % 4 == cls; k = ks[m].astype(np.float64); Km = int(m.sum()); P = Pk[m].mean()
    clist = cores if cls == 1 else [c for c in cores if c % 2 == 0]
    # PNT counts N_c^s(k)
    Ncs = {}
    mm = np.arange(2 if cls == 1 else 1, int(math.sqrt(x2 - x1)) + 2, 2)
    for c in clist:
        for s in (1, -1):
            v = np.zeros(Km)
            for a in mm:
                y = k + s * c * a * a; ok = (y >= x1) & (y < x2)
                if ok.any(): v[ok] += 2 / np.log(y[ok])
            Ncs[(c, s)] = v
    def model_pair(c, cp):
        tot = 0.0
        for s in (1, -1):
            for sp in (1, -1):
                sgn = 1 if cls == 1 else s * sp
                M = (Ncs[(c, s)] * Ncs[(cp, sp)]).mean()
                tot += sgn * M * Eq_product(c, s, cp, sp, cls)
        if cls == 1 and ((c % 2) != (cp % 2)): tot = 0.0      # (2/k) averages to zero
        return tot / P
    out = {"K": Km, "P": P}
    # exact own and cross, with group bootstrap for c <= 30
    Bm = Bk[:, m]; nm = nk[:, m]
    V_exact = ((Bm.sum(axis=0) ** 2 - nm.sum(axis=0)) / Pk[m]).mean()
    out["V_exact"] = V_exact
    own_ex = {c: ((Bm[i] ** 2 - nm[i]) / Pk[m]).mean() for i, c in enumerate(cores) if c in clist}
    own_mod = {c: model_pair(c, c) for c in clist}
    out["own"] = {c: (own_ex[c], own_mod[c]) for c in clist}
    small = [c for c in clist if c <= 30]
    cross_ex, cross_mod = {}, {}
    for i, c in enumerate(small):
        for cp in small[i + 1:]:
            ic, icp = cores.index(c), cores.index(cp)
            cross_ex[(c, cp)] = (2 * Bm[ic] * Bm[icp] / Pk[m]).mean()
            cross_mod[(c, cp)] = model_pair(c, cp)
    # bootstrap s.e. for the exact small-core terms (16-group prime bootstrap, correct baselines)
    rng = np.random.default_rng(5); B = 200
    W = rng.multinomial(G, np.ones(G) / G, size=B).astype(float)
    idx_small = [cores.index(c) for c in small]
    Bg_s = Bg[idx_small][:, :, m].astype(np.float64); ng_s = ng[idx_small][:, :, m].astype(np.float64); Pg = ng[:, :, m].sum(axis=0, dtype=np.int64).astype(np.float64)   # (G, Km)
    own_se, cross_se = {}, {}
    acc_o = {c: [] for c in small}; acc_x = {key: [] for key in cross_ex}
    for b in range(B):
        w = W[b]; Bw = np.einsum("g,cgk->ck", w, Bg_s); nw = np.einsum("g,cgk->ck", w ** 2, ng_s); Pw = w @ Pg
        for i, c in enumerate(small): acc_o[c].append(((Bw[i] ** 2 - nw[i]) / Pw).mean())
        for (c, cp) in cross_ex: acc_x[(c, cp)].append((2 * Bw[small.index(c)] * Bw[small.index(cp)] / Pw).mean())
    out["own_se"] = {c: float(np.std(acc_o[c])) for c in small}
    out["cross"] = {f"{c},{cp}": (cross_ex[(c, cp)], cross_mod[(c, cp)], float(np.std(acc_x[(c, cp)]))) for (c, cp) in cross_ex}
    # cumulative series: exact (own + cross among cores <= C) vs model, for C in a grid
    grid = [1, 2, 3, 5, 10, 20, 30, 50, 70, 100, 150, 210]
    cum = {}
    for C in grid:
        cs = [c for c in clist if c <= C]; idx = [cores.index(c) for c in cs]
        ex = ((Bm[idx].sum(axis=0) ** 2 - nm[idx].sum(axis=0)) / Pk[m]).mean()
        ex_own = sum(own_ex[c] for c in cs); mod_own = sum(own_mod[c] for c in cs)
        mod_cross = sum(model_pair(c, cp) for i, c in enumerate(cs) for cp in cs[i + 1:]) if C <= 30 else float("nan")
        cum[C] = (ex, ex_own, mod_own, mod_cross)
    out["cum"] = cum
    # buckets: exact own of each bucket and cross with the <=210 part
    names = ["P+<=71", "71<P+<=300", "300<P+<=2000", "P+>2000"]
    Bsmall = Bm[:NS].sum(axis=0); nsmall = nm[:NS].sum(axis=0)
    bk = {}
    for j, nm_ in enumerate(names):
        i = NS + j
        bk[nm_] = (((Bm[i] ** 2 - nm[i]) / Pk[m]).mean(), (2 * Bm[i] * Bsmall / Pk[m]).mean(), nm[i].mean())
    out["buckets"] = bk
    # smooth coherence index I(k) = sum_{q<=71} chi_k(q) log q / q vs the rough part
    I = np.zeros(Km)
    for q in primerange(3, 72):
        sym = np.array([leg(int(kk), q) for kk in ks[m]]) * (1 if cls == 1 else leg(-1, q))   # (q/k) = sigma (k/q)
        I += sym * math.log(q) / q
    rough_idx = [i for i, c in enumerate(cores) if c in clist and max(fac[c], default=1) > 71] + [NS + 1, NS + 2, NS + 3]
    smooth_idx = [i for i, c in enumerate(cores) if c in clist and max(fac[c], default=1) <= 71] + [NS]
    Br = Bm[rough_idx].sum(axis=0); Bs = Bm[smooth_idx].sum(axis=0); nr = nm[rough_idx].sum(axis=0); ns = nm[smooth_idx].sum(axis=0)
    out["smooth_rough"] = {"own_s": ((Bs ** 2 - ns) / Pk[m]).mean(), "own_r": ((Br ** 2 - nr) / Pk[m]).mean(), "cross": (2 * Bs * Br / Pk[m]).mean(),
                           "corr(Bs,Br)": float(np.corrcoef(Bs, Br)[0, 1]), "corr(I,Bs)": float(np.corrcoef(I, Bs)[0, 1]), "corr(I,Br)": float(np.corrcoef(I, Br)[0, 1]),
                           "slope Br~Bs": float(np.polyfit(Bs, Br, 1)[0]), "mean ns": ns.mean(), "mean nr": nr.mean()}
    res[cls] = out
    print(f"=== class k = {cls} mod 4: K = {Km}, P = {P:.1f}, V exact = {V_exact:+.4f} ===")
    print("own terms (exact, model, se):")
    for c in clist:
        if c <= 30 or c in (31, 42, 66, 70, 105, 110, 130, 210): print("  c=%3d  exact %+.4f  model %+.4f%s" % (c, own_ex[c], own_mod[c], ("  se %.4f" % out["own_se"][c]) if c <= 30 else ""))
    print("cross terms c,c' <= 10 (exact, model, se):")
    for (c, cp) in cross_ex:
        if cp <= 10: print("  (%d,%d)  exact %+.4f  model %+.4f  se %.4f" % (c, cp, cross_ex[(c, cp)], cross_mod[(c, cp)], out["cross"][f"{c},{cp}"][2]))
    print("cumulative over cores <= C: exact(own+cross) | exact own | model own | model cross")
    for C, v in cum.items(): print("  C=%3d  %+.4f  %+.4f  %+.4f  %+.4f" % (C, *v))
    print("buckets (own, cross with cores<=210, mean count):", {a: tuple(round(x, 4) for x in b) for a, b in bk.items()})
    print("smooth/rough:", {a: round(b, 4) for a, b in out["smooth_rough"].items()})
json.dump({str(c): {kk: (vv if not isinstance(vv, dict) else {str(a): b for a, b in vv.items()}) for kk, vv in o.items()} for c, o in res.items()}, open(f"model_{tag}.json", "w"), indent=1, default=float)
