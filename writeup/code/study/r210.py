#!/usr/bin/env python3
"""Round 210: an adversary (classifier) looks for a third layer of the primes.

Stages (argument):
  predict : analytic predictions (no primes used): number variance of the z-sieve
            models from the exact pair function S_z, the zeros' modulation, AUCs.
  synth   : generator validation on synthetic-vs-synthetic rows and the planted
            power ladder (no real primes used).
  run     : the registered run on the real primes.
Registration: writeup/data/study/preregister/round210.txt
Scratch: R210_TMP (member arrays are dumped there for r210_check.py).
"""
import sys, os, json, time
import numpy as np

LO = 10**9
L = 8 * 10**7                      # main range [LO, LO + L)
DECOY = LO + 10**8                 # decoy range [DECOY, DECOY + L)
PAD = 2 * 10**5                    # members generated up to LO + L + PAD
REG = [(0, 4 * 10**7), (4 * 10**7, 6 * 10**7), (6 * 10**7, 8 * 10**7)]  # Tr, T1, T2
W = 256
HS = (1000, 10000, 100000)
SEG = 10**7
TMP = os.environ.get("R210_TMP", "/home/bas/.claude/jobs/984f6317/tmp/r210")
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "data", "study")
ZEROS = os.path.join(HERE, "..", "..", "data", "riemann", "zeros_40000_flint.txt")
EULER = 0.5772156649015329


def small_primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n**0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def rough(lo, hi, z):
    """sorted int64 array of the n in [lo, hi) with no prime factor <= z (lo > z)."""
    ps = small_primes(z)
    out = []
    for a in range(lo, hi, SEG):
        b = min(a + SEG, hi)
        s = np.ones(b - a, bool)
        for p in ps:
            s[(-a) % p::p] = False
        out.append(np.nonzero(s)[0] + a)
    return np.concatenate(out)


def primes_in(lo, hi):
    return rough(lo, hi, int(hi**0.5) + 1)


def Wz(z):
    ps = small_primes(z).astype(float)
    return float(np.prod(1 - 1 / ps))


def zero_mod(n, K=40000):
    """relative density correction of the primes at n from the first K zeros:
    theta'(n) = 1 - n^(-1/2) (1/2 + 2 sum_k cos(gamma_k ln n))."""
    g = np.loadtxt(ZEROS)[:K]
    ln = np.log(n.astype(float))
    s = np.zeros(len(n))
    for i in range(0, len(g), 500):
        s += np.cos(np.outer(ln, g[i:i + 500])).sum(1)
    return -(0.5 + 2 * s) / np.sqrt(n.astype(float))


# ---------------------------------------------------------------- generators
def gen_F0(lo, hi, rng):
    out = []
    for a in range(lo, hi, SEG):
        b = min(a + SEG, hi)
        n = np.arange(a, b)
        out.append(n[rng.random(b - a) < 1 / np.log(n)])
    return np.concatenate(out)


def gen_thin(r, z, rng, mod=None):
    """F1/F2: keep each z-rough number with probability 1/(ln n D_z); F3: times (1 + mod(n)).
    D_z is the measured density of the z-rough numbers in the range, not the Mertens product
    W(z): at n = 1e9, z = 1000 the two differ by +0.50 % (u = ln n / ln z = 3, Buchstab's
    omega(3) e^gamma = 1.0052), and a thinning by 1/(ln n W(z)) gives a fake that is 0.5 % too dense."""
    q = 1 / (np.log(r) * (len(r) / float(r[-1] - r[0] + 1)))
    if mod is not None:
        grid, val = mod
        q = q * (1 + np.interp(r, grid, val))
    return r[rng.random(len(r)) < q]


def gen_F4(r, members, lo, B, rng, plant=0.0):
    """uniform k_j-subset of the rough numbers r in each block [lo + jB, lo + (j+1)B),
    k_j = number of `members` in the block.  plant > 0: two candidate subsets per block,
    the one with fewer adjacent-rough selected pairs is taken with probability (1+plant)/2."""
    b = ((r - lo) // B).astype(np.int32)
    nb = int(b[-1]) + 1
    k = np.bincount((members - lo) // B, minlength=nb)[:nb].astype(np.int32)
    start = np.searchsorted(b, np.arange(nb)).astype(np.int32)

    def draw():
        key = b + rng.random(len(r))
        order = np.argsort(key).astype(np.int32)
        del key
        bo = b[order]
        keep = (np.arange(len(r), dtype=np.int32) - start[bo]) < k[bo]
        sel = np.zeros(len(r), bool)
        sel[order[keep]] = True
        return sel
    s1 = draw()
    if plant <= 0:
        return r[s1]
    s2 = draw()
    same = b[:-1] == b[1:]
    t1 = np.bincount(b[:-1][s1[:-1] & s1[1:] & same], minlength=nb)
    t2 = np.bincount(b[:-1][s2[:-1] & s2[1:] & same], minlength=nb)
    u = rng.random(nb)
    take1 = np.where(t1 == t2, u < 0.5, np.where(t1 < t2, u < (1 + plant) / 2, u >= (1 + plant) / 2))
    return r[np.where(take1[b], s1, s2)]


# ---------------------------------------------------------------- features
def features(m, lo):
    """m: sorted members in [lo, lo + L + PAD).  One row per window of W gaps."""
    nw = (len(m) - 1) // W
    m0 = m[0:nw * W:W]
    m1 = m[W:nw * W + 1:W]
    G = np.diff(m[:nw * W + 1]).astype(np.int16).reshape(nw, W)
    lam = np.log(m0.astype(float))[:, None]
    U = G / lam
    F = {}; names = {}
    # (a) local
    a = []; an = []
    for g in range(1, 61):
        a.append((G == g).mean(1)); an.append(f"h{g}")
    a.append((G > 60).mean(1)); an.append("h>60")
    c = (G % 3).astype(np.int8)
    p2 = c[:, :-1] * 3 + c[:, 1:]
    for v in range(9):
        a.append((p2 == v).mean(1)); an.append(f"pair3_{v//3}{v%3}")
    p3 = p2[:, :-1] * 3 + c[:, 2:]
    for v in range(27):
        a.append((p3 == v).mean(1)); an.append(f"trip3_{v//9}{(v//3)%3}{v%3}")
    small = (G % 2 == 0) & (G <= 12)
    idx = np.where(small[:, :-1] & small[:, 1:], (G[:, :-1] // 2 - 1) * 6 + (G[:, 1:] // 2 - 1), -1)
    for v in range(36):
        a.append((idx == v).mean(1)); an.append(f"sp_{2*(v//6)+2}_{2*(v%6)+2}")
    for q in (10, 14, 30, 210):
        a.append((G % q == 0).mean(1)); an.append(f"div{q}")
    c30 = G % 30
    for v in range(2, 30, 2):
        a.append((c30 == v).mean(1)); an.append(f"m30_{v}")
    Us = U / U.mean(1, keepdims=True)       # scaled by the window's own mean: density-free
    a.append((Us**2).mean(1)); an.append("u2")
    a.append((Us**3).mean(1)); an.append("u3")
    for k in (1, 2, 3):
        a.append((Us[:, :-k] * Us[:, k:]).mean(1)); an.append(f"ac{k}")
    a.append(Us.max(1)); an.append("umax")
    F["a"] = np.array(a, dtype=np.float32).T; names["a"] = an
    del a, p2, p3, idx, c30, small, c
    # (b) Fourier of the normalised gap sequence
    # (repair, slip 2: with u = g/ln n the sum of the spectrum is the gap variance in units of ln n,
    #  while the histogram of (a) gives it in integers: a + b read ln n linearly (decoy AUC 0.69).
    #  The spectrum is now taken of u' = g/mean(g) of the window, like the moments of (a).)
    P = np.abs(np.fft.rfft(Us - 1, axis=1))**2 / W
    del Us, U
    b_ = [P[:, k] for k in range(1, 17)] + [P[:, 17:33].mean(1), P[:, 33:65].mean(1), P[:, 65:129].mean(1)]
    F["b"] = np.array(b_).T
    names["b"] = [f"P{k}" for k in range(1, 17)] + ["P17-32", "P33-64", "P65-128"]
    # (c) raw sequence
    # (repair after the decoy failed, slip 1: g/lambda lies on a lattice that depends on ln n and a
    #  tree separates two ranges by it; the raw integer gaps carry no such lattice)
    F["c"] = G.astype(np.float32); names["c"] = [f"g{i}" for i in range(W)]
    # (d) counts
    lam0 = lam[:, 0]
    # (repair, slip 1: integer counts minus H/lambda lie on a lattice that depends on ln n; a uniform
    #  dither of one lattice step removes it and adds 1/12 (counts) or 1/3 (span) to the variance)
    dith = np.random.default_rng(777 + len(m))
    d = [((m1 - m0 + dith.uniform(-1, 1, nw)) / lam0 - W) / np.sqrt(W)]; dn = ["span"]
    for H in HS:
        N = np.searchsorted(m, m0 + H, side="right") - np.searchsorted(m, m0, side="right")
        d.append((N + dith.uniform(-0.5, 0.5, nw) - H / lam0) / np.sqrt(H / lam0)); dn.append(f"N{H}")
    F["d"] = np.array(d).T; names["d"] = dn
    # counts without the span, for the combined set (slip 1: the raw-gap histogram of (a) gives the mean
    # gap in integers and the span gives it in units of ln n: together they are a linear read-out of ln n)
    F["dn"] = F["d"][:, 1:]; names["dn"] = dn[1:]
    off = m0 - lo
    reg = np.full(nw, -1)
    for i, (x, y) in enumerate(REG):
        reg[(off >= x) & (off + np.maximum(m1 - m0, HS[-1]) < y)] = i
    return dict(F=F, names=names, off=off, reg=reg)


def leak_features(m):
    """(e) trial division of the members: counts per window of members with a prime
    factor <= 13, in (13, 100], in (100, 1000]; and the fraction of odd gaps."""
    nw = (len(m) - 1) // W
    mm = m[:nw * W]
    out = []
    for lo_, hi_ in ((1, 13), (13, 100), (100, 1000)):
        hit = np.zeros(len(mm), bool)
        for p in small_primes(hi_):
            if p > lo_:
                hit |= (mm % p == 0)
        out.append(hit.reshape(nw, W).sum(1))
    out.append((np.diff(m[:nw * W + 1]) % 2 == 1).reshape(nw, W).mean(1))
    return np.array(out).T.astype(float)


# ---------------------------------------------------------------- classification
def auc(s_pos, s_neg):
    from scipy.stats import rankdata
    r = rankdata(np.concatenate([s_pos, s_neg]))
    n1, n2 = len(s_pos), len(s_neg)
    return (r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n2)


def auc_boot(sp, sn, bp, bn, rng, nboot=200):
    """block bootstrap over position blocks shared by both classes."""
    a0 = auc(sp, sn)
    ids = np.union1d(bp, bn)
    ip = [np.nonzero(bp == i)[0] for i in ids]
    in_ = [np.nonzero(bn == i)[0] for i in ids]
    v = []
    for _ in range(nboot):
        ch = rng.integers(0, len(ids), len(ids))
        p = np.concatenate([ip[j] for j in ch]); n = np.concatenate([in_[j] for j in ch])
        v.append(auc(sp[p], sn[n]))
    return float(a0), float(np.std(v))


def classify(fa, fb, sets, rng, label, models=("hgb", "log"), topk=6):
    """fa = class 1 ('real' side), fb = class 0 (fake).  Train on region 0, test on 1, 2."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    res = {}
    BL = 2 * 10**5
    for st in sets:
        parts = st.split("+")
        Xa = np.hstack([fa["F"][p] for p in parts]); Xb = np.hstack([fb["F"][p] for p in parts])
        nm = sum([fa["names"][p] for p in parts], [])
        tr = np.vstack([Xa[fa["reg"] == 0], Xb[fb["reg"] == 0]])
        ytr = np.r_[np.ones((fa["reg"] == 0).sum()), np.zeros((fb["reg"] == 0).sum())]
        for mod in models:
            if mod == "hgb":
                clf = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.08, max_leaf_nodes=8,
                                                     min_samples_leaf=40, l2_regularization=1.0,
                                                     early_stopping=True, validation_fraction=0.2,
                                                     n_iter_no_change=15, random_state=1)
                clf.fit(tr, ytr); sc = lambda X: clf.predict_proba(X)[:, 1]
            else:
                ss = StandardScaler().fit(tr)
                # linear + squared terms (variance differences are even in the features)
                def aug(X):
                    Z = ss.transform(X).astype(np.float32)
                    return np.hstack([Z, Z**2])
                lr = LogisticRegression(C=0.05, max_iter=300).fit(aug(tr), ytr)
                sc = lambda X: lr.decision_function(aug(X))
            for t in (1, 2):
                ma, mb = fa["reg"] == t, fb["reg"] == t
                a_, se = auc_boot(sc(Xa[ma]), sc(Xb[mb]), fa["off"][ma] // BL, fb["off"][mb] // BL, rng)
                res[f"{st}|{mod}|T{t}"] = [round(a_, 4), round(se, 4), int(ma.sum()), int(mb.sum())]
    if "d" in fa["F"]:
        # single-feature attributions on both test ranges: plain and |x - train median|, over a, b, d
        top = []
        for st in ("a", "b", "d"):
            for j, n_ in enumerate(fa["names"][st]):
                xa, xb = fa["F"][st][:, j], fb["F"][st][:, j]
                med = np.median(np.r_[xa[fa["reg"] == 0], xb[fb["reg"] == 0]])
                row = [n_]
                for t in (1, 2):
                    ma, mb = fa["reg"] == t, fb["reg"] == t
                    row += [round(float(auc(xa[ma], xb[mb])), 4), round(float(auc(np.abs(xa[ma] - med), np.abs(xb[mb] - med))), 4)]
                top.append(row)
        top.sort(key=lambda r: -min(max(abs(r[1] - .5), abs(r[2] - .5)), max(abs(r[3] - .5), abs(r[4] - .5))))
        res["top_features [name, T1 plain, T1 absdev, T2 plain, T2 absdev]"] = top[:topk]
        res["single"] = {r[0]: r[1:] for r in top if r[0] in ("span", "N1000", "N10000", "N100000", "P1", "P2", "h2", "h6", "u2")}
    print(label, json.dumps({k: v for k, v in res.items() if "|" in k}), flush=True)
    return res


def pooled_scan(fa, fb, sets=("a", "b", "d"), regs=(1, 2), top=8, BL=5 * 10**5):
    """plain two-sample scan over the held-out windows.  For every feature: the z of the
    difference of the means and of the difference of the variances (second moments about the
    class mean), both from differences of position-block means (blocks of BL integers, the
    same blocks in both classes), so that overlapping count intervals and paired surrogates
    get an honest standard error."""
    zs = []
    ma = np.isin(fa["reg"], regs); mb = np.isin(fb["reg"], regs)
    ba = fa["off"][ma] // BL; bb = fb["off"][mb] // BL
    ids = np.intersect1d(ba, bb)
    ia = np.searchsorted(ids, ba); ib = np.searchsorted(ids, bb)
    oka = (ia < len(ids)) & (ids[np.minimum(ia, len(ids) - 1)] == ba)
    okb = (ib < len(ids)) & (ids[np.minimum(ib, len(ids) - 1)] == bb)
    ia, ib = ia[oka], ib[okb]
    na = np.bincount(ia, minlength=len(ids)); nb = np.bincount(ib, minlength=len(ids))
    nblk = len(ids)
    for st in sets:
        for j, n_ in enumerate(fa["names"][st]):
            xa = fa["F"][st][ma, j].astype(float)[oka]; xb = fb["F"][st][mb, j].astype(float)[okb]
            va, vb = xa.var(), xb.var()
            if va == 0 or vb == 0:
                continue
            dm = np.bincount(ia, xa, nblk) / na - np.bincount(ib, xb, nblk) / nb
            dv = np.bincount(ia, (xa - xa.mean())**2, nblk) / na - np.bincount(ib, (xb - xb.mean())**2, nblk) / nb
            zm = dm.mean() / (dm.std(ddof=1) / np.sqrt(nblk))
            zv = dv.mean() / (dv.std(ddof=1) / np.sqrt(nblk))
            zs.append((n_, float(zm), float(zv), float(xa.mean()), float(xb.mean()), float(va / vb)))
    zm = sorted(zs, key=lambda t: -abs(t[1])); zv = sorted(zs, key=lambda t: -abs(t[2]))
    return {"n_features": len(zs), "n_blocks": int(nblk), "n_mean_above_3": sum(abs(t[1]) > 3 for t in zs),
            "n_var_above_3": sum(abs(t[2]) > 3 for t in zs),
            "max_abs_z_mean": abs(zm[0][1]), "max_abs_z_var": abs(zv[0][2]),
            "top_mean [name, z_mean, z_var, mean1, mean0, var ratio]": [list(t) for t in zm[:top]],
            "top_var": [list(t) for t in zv[:top]],
            "all": {t[0]: [round(t[1], 2), round(t[2], 2)] for t in zs},
            "d": {t[0]: list(t[1:]) for t in zs if t[0] in ("span", "N1000", "N10000", "N100000")}}


# ---------------------------------------------------------------- predictions
def pair_fn(z, D):
    """S_z(d) for d = 0..D-1 (S_z(0) unused)."""
    ps = small_primes(z)
    s = np.zeros(D)
    s[2::2] = 2.0
    for p in ps[1:]:
        p = int(p)
        s *= 1 - 1 / (p - 1)**2
        s[p::p] *= (p - 1) / (p - 2) / (1 - 1 / (p - 1)**2) * (1 - 1 / (p - 1)**2)
    return s


def var_model(z, H, rho, S=None):
    if S is None:
        S = pair_fn(z, H)
    d = np.arange(1, H)
    return H * rho - (H * rho)**2 + 2 * rho**2 * float(((H - d) * S[1:H]).sum())


def auc_var(vf, vr):
    """AUC of |x| between two centred normals: (2/pi) arctan(sd_f/sd_r)."""
    return 2 / np.pi * np.arctan(np.sqrt(vf / vr))


def stage_predict():
    x = LO + L / 2
    lam = np.log(x); rho = 1 / lam
    out = {"x": x, "lambda": lam}
    Sfull = pair_fn(10**5, 10**5 + 1)
    S = {z: pair_fn(z, 10**5 + 1) for z in (100, 1000, 3000)}
    tab = {}
    for H in (500, 1000, 5300, 10000, 20000, 100000):
        vr = var_model(None, H, rho, Sfull)
        ms = H / lam**2 * (lam - np.log(H) + 1 - EULER - np.log(2 * np.pi))
        row = {"real_HL": vr, "real_MS_formula": ms, "poisson": H * rho * (1 - rho)}
        for z in S:
            row[f"z{z}"] = var_model(z, H, rho, S[z])
        tab[H] = row
    out["variance"] = tab
    # zeros' modulation of the counts
    grid = np.arange(LO, LO + L + PAD + 5000, 5000)
    val = zero_mod(grid)
    cum = np.concatenate([[0], np.cumsum((val[1:] + val[:-1]) / 2 * 5000 / np.log(grid[:-1] + 2500.0))])
    out["mod_density_rms"] = float(val.std()); out["mod_density_mean"] = float(val.mean())
    mv = {}
    for H in (10000, 100000):
        k = H // 5000
        M = cum[k:] - cum[:-k]
        mv[H] = {"all": float(M.var()), "mean": float(M.mean()),
                 "T1": float(M[REG[1][0] // 5000:REG[1][1] // 5000].var()),
                 "T2": float(M[REG[2][0] // 5000:REG[2][1] // 5000 - k].var())}
    out["mod_count_var"] = mv
    pred = {}
    for H in HS:
        t = tab[H]; vr = t["real_HL"]
        pred[H] = {"F0": auc_var(t["poisson"], vr), "F1": auc_var(t["z100"], vr), "F2": auc_var(t["z1000"], vr),
                   "F3": auc_var(t["z1000"] + mv.get(H, {"all": 0})["all"], vr),
                   "F1_vs_F2": auc_var(t["z100"], t["z1000"]), "F2_vs_z3000": auc_var(t["z1000"], t["z3000"])}
    t = tab[5300]
    pred["span(H=5300)"] = {"F0": auc_var(t["poisson"], t["real_HL"]), "F1": auc_var(t["z100"], t["real_HL"]),
                            "F2": auc_var(t["z1000"], t["real_HL"]), "F1_vs_F2": auc_var(t["z100"], t["z1000"])}
    out["auc_single_feature"] = pred
    # F4-type surrogates, sub-interval H at the start of a block B (Gaussian conditioning):
    # N_H^fake = beta (k - E) + noise, Var = beta^2 V_real(B) + V_z(H) - beta^2 V_z(B), beta = Cov_z(N_H, N_B)/V_z(B)
    f4 = {}
    for name, z, B, H in (("F4 z1000 B1000 H500", 1000, 1000, 500), ("F4x z100 B20000 H1000", 100, 20000, 1000),
                          ("F4x z100 B20000 H10000", 100, 20000, 10000), ("F4y z1000 B20000 H10000", 1000, 20000, 10000),
                          ("F4y z1000 B20000 H1000", 1000, 20000, 1000)):
        Sz = S[z]
        vH, vB, vBH = var_model(z, H, rho, Sz), var_model(z, B, rho, Sz), var_model(z, B - H, rho, Sz)
        beta = (vB + vH - vBH) / 2 / vB
        vf = beta**2 * var_model(None, B, rho, Sfull) + vH - beta**2 * vB
        vr = var_model(None, H, rho, Sfull)
        f4[name] = {"var_fake": vf, "var_real": vr, "ratio": vf / vr, "auc": auc_var(vf, vr)}
    out["F4_block_aligned"] = f4
    out["tail"] = {f"sum_p>{z} 1/(p-1)^2": float(sum(1 / (p - 1.0)**2 for p in small_primes(10**6) if p > z)) for z in (100, 1000, 3000)}
    json.dump(out, open(os.path.join(DATA, "r210_predict.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


# ---------------------------------------------------------------- stages
def vm():
    for ln in open("/proc/self/status"):
        if ln.startswith(("VmSize", "VmRSS")):
            print(ln.strip(), end="  ")
    print(flush=True)


def stage_synth():
    rng = np.random.default_rng(210)
    t0 = time.time(); out = {}
    hi = LO + L + PAD
    M = {}                                   # all member sets first (offsets, uint32), then the classifier
    pk = lambda v: (v - LO).astype(np.uint32)
    r = rough(LO, hi, 3000); PR = gen_thin(r, 3000, rng); M["PR"] = pk(PR); del r
    r = rough(LO, hi, 100); M["F1"] = pk(gen_thin(r, 100, rng)); M["F4x"] = pk(gen_F4(r, PR, LO, 20000, rng)); del r
    r = rough(LO, hi, 1000)
    M["F2"] = pk(gen_thin(r, 1000, rng)); M["F2b"] = pk(gen_thin(r, 1000, rng))
    F4 = gen_F4(r, PR, LO, 1000, rng); M["F4"] = pk(F4)
    b = ((r - LO) // 1000).astype(np.int32)
    def adjfreq(mem):
        sel = np.zeros(len(r), bool); sel[np.searchsorted(r, mem)] = True; return float((sel[:-1] & sel[1:] & (b[:-1] == b[1:])).sum() / sel.sum())
    base = adjfreq(F4); shift = {}
    for dl in (1.0, 0.5, 0.25):
        Fp = gen_F4(r, PR, LO, 1000, rng, plant=dl)
        shift[dl] = adjfreq(Fp) / base - 1; M[f"plant{dl}"] = pk(Fp)
    del r, b, F4, Fp, PR
    vm()
    out["counts"] = {k: int(len(v)) for k, v in M.items()}
    out["adjacent-pair frequency (F4)"] = base
    F = lambda k: features(M[k].astype(np.int64) + LO, LO)
    sets = ["a", "b", "d", "a+b+dn"]
    f2, pr, f4 = F("F2"), F("PR"), F("F4")
    out["palm_var"] = {}
    def pv(k, f):
        out["palm_var"][k] = {n: float(np.var(f["F"]["d"][f["reg"] >= 0, j])) for j, n in enumerate(f["names"]["d"])}
    pv("F2", f2); pv("PR", pr)
    x = F("F2b"); out["S1 F2 vs F2'"] = classify(f2, x, sets, rng, "S1"); out["S1 pooled"] = pooled_scan(f2, x)
    vm()
    x = F("F1"); pv("F1", x); out["S2 F2 vs F1"] = classify(f2, x, sets, rng, "S2"); out["S2 pooled"] = pooled_scan(f2, x)
    del f2
    out["S3 PR vs F4(PR;1000,1000)"] = classify(pr, f4, sets, rng, "S3"); out["S3 pooled"] = pooled_scan(pr, f4)
    x = F("F4x"); out["S4 PR vs F4x(PR;100,20000)"] = classify(pr, x, sets, rng, "S4"); out["S4 pooled"] = pooled_scan(pr, x)
    del pr
    for dl in (1.0, 0.5, 0.25):
        x = F(f"plant{dl}")
        rr = classify(x, f4, ["a", "a+b+dn"], rng, f"plant {dl} shift {shift[dl]:.4f}")
        rr["relative shift of adjacent-rough pair frequency"] = shift[dl]
        rr["pooled"] = pooled_scan(x, f4)
        out[f"plant {dl}"] = rr
    vm()
    out["seconds"] = time.time() - t0
    json.dump(out, open(os.path.join(DATA, "r210_synth.json"), "w"), indent=1)


def stage_run():
    rng = np.random.default_rng(2100)
    t0 = time.time(); out = {}
    hi = LO + L + PAD
    grid = np.arange(LO, hi + 5000, 5000); mod = (grid, zero_mod(grid))
    R = primes_in(LO, hi)
    pk = lambda v: (v - LO).astype(np.uint32)
    M = {"R": pk(R)}
    M["Rd"] = (primes_in(DECOY, DECOY + L + PAD) - DECOY).astype(np.uint32)
    print("primes", len(M["R"]), len(M["Rd"]), time.time() - t0, flush=True)
    M["F0"] = pk(gen_F0(LO, hi, rng))
    r = rough(LO, hi, 100)
    M["F1"] = pk(gen_thin(r, 100, rng))
    M["F4x"] = pk(gen_F4(r, R, LO, 20000, rng))
    del r
    r = rough(LO, hi, 1000)
    M["F2"] = pk(gen_thin(r, 1000, rng))
    M["F3"] = pk(gen_thin(r, 1000, rng, mod=mod))
    M["F4"] = pk(gen_F4(r, R, LO, 1000, rng))
    M["F4b"] = pk(gen_F4(r, R, LO, 1000, rng))             # second independent draw
    M["F4y"] = pk(gen_F4(r, R, LO, 20000, rng))
    del r, R
    np.savez_compressed(os.path.join(TMP, "members.npz"), **M)
    out["counts"] = {k: int(len(v)) for k, v in M.items()}
    vm()
    # the decoy keeps its true ln n: its features take logs of the true positions
    base = lambda k: DECOY if k == "Rd" else LO
    F = lambda k: features(M[k].astype(np.int64) + base(k), base(k))
    fR = F("R")
    out["palm_var"] = {}
    S = ["a", "b", "c", "d", "a+b+dn"]
    leR = leak_features(M["R"].astype(np.int64) + LO)
    out["leak (e)"] = {}
    f4 = None
    for k in ("Rd", "F0", "F1", "F2", "F3", "F4", "F4b", "F4x", "F4y"):
        fk = F(k)
        out["palm_var"][k] = {n: float(np.var(fk["F"]["d"][fk["reg"] >= 0, j])) for j, n in enumerate(fk["names"]["d"])}
        out[f"R vs {k}"] = classify(fR, fk, S, rng, f"R vs {k}")
        # plain two-sample scans (means and variances of every feature over the held-out windows)
        out[f"pooled R vs {k}"] = pooled_scan(fR, fk)
        out[f"pooled R vs {k} T1"] = pooled_scan(fR, fk, regs=(1,), top=4)
        out[f"pooled R vs {k} T2"] = pooled_scan(fR, fk, regs=(2,), top=4)
        if k in ("Rd", "F0", "F1", "F2", "F3", "F4"):
            lk = leak_features(M[k].astype(np.int64) + base(k))
            if np.vstack([leR, lk]).std(0).max() == 0:
                out["leak (e)"][k] = "all features constant and equal in both classes: AUC = 0.5 exactly"
            else:
                nm = ["e13", "e100", "e1000", "odd"]
                out["leak (e)"][k] = classify(dict(F={"e": leR}, names={"e": nm}, off=fR["off"], reg=fR["reg"]),
                                              dict(F={"e": lk}, names={"e": nm}, off=fk["off"], reg=fk["reg"]),
                                              ["e"], rng, f"leak R vs {k}", models=("hgb",))
        if k == "F4":
            f4 = fk
        if k == "F4b":
            out["F4 vs F4b"] = classify(f4, fk, ["a", "b", "d", "a+b+dn"], rng, "F4 vs F4b")
            out["pooled F4 vs F4b"] = pooled_scan(f4, fk)
        json.dump(out, open(os.path.join(DATA, "r210.json"), "w"), indent=1)
    out["palm_var"]["R"] = {n: float(np.var(fR["F"]["d"][fR["reg"] >= 0, j])) for j, n in enumerate(fR["names"]["d"])}
    vm()
    out["seconds"] = time.time() - t0
    json.dump(out, open(os.path.join(DATA, "r210.json"), "w"), indent=1)


if __name__ == "__main__":
    {"predict": stage_predict, "synth": stage_synth, "run": stage_run}[sys.argv[1]]()
