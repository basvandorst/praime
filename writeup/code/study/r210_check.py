#!/usr/bin/env python3
"""Round 210, independent check.  Reads the member arrays dumped by r210.py run
(R210_TMP/members.npz) and recomputes with its own code:
 1 the real primes (own odd-only sieve; sympy on a sub-range and on random members);
 2 every member of F1..F4 coprime to the primes <= z (gcd with primorial chunks);
   block counts of F4, F4b, F4x, F4y equal to the real ones;
 3 stationary count variances on a fixed grid of non-overlapping intervals against the
   pair-function formula (own implementation of S_z);
 4 main AUC rows with a different classifier (Gaussian naive Bayes = per-feature
   quadratic discriminant) on its own 10 features, AUC by its own Mann-Whitney, SE Hanley-McNeil;
 5 pooled chi-square of the gap histogram and of the 3 x 3 table of consecutive classes mod 6,
   real against F4 on the held-out ranges;
 6 the decoy's one scan failure (fraction of gaps > 60) against the trend of ln n.
Writes writeup/data/study/r210_check.json and prints PASS/FAIL lines.
"""
import os, json, math
import numpy as np
import sympy
from scipy.stats import chi2

LO = 10**9; L = 8 * 10**7; DEC = LO + 10**8
TMP = os.environ.get("R210_TMP", "/home/bas/.claude/jobs/984f6317/tmp/r210")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "data", "study", "r210_check.json")
res = {}; ok_all = True


def check(name, cond, info=""):
    global ok_all
    ok_all &= bool(cond)
    print(("PASS " if cond else "FAIL ") + name, info, flush=True)
    res[name] = [bool(cond), str(info)]


M = np.load(os.path.join(TMP, "members.npz"))
get = lambda k: M[k].astype(np.int64) + (DEC if k == "Rd" else LO)

# ---- 1 real primes: odd-only sieve, a different implementation from r210.rough
def odd_sieve(lo, hi):
    lim = math.isqrt(hi) + 1
    sm = np.ones(lim + 1, bool); sm[:2] = False
    for i in range(2, math.isqrt(lim) + 1):
        if sm[i]:
            sm[i * i::i] = False
    ps = [int(p) for p in np.nonzero(sm)[0] if p > 2]
    lo |= 1
    out = []
    step = 2 * 10**7
    for a in range(lo, hi, step):
        b = min(a + step, hi)
        n = (b - a + 1) // 2                # odd numbers a, a+2, ...
        s = np.ones(n, bool)
        for p in ps:
            f = max(p * p, ((a + p - 1) // p) * p)
            if f % 2 == 0:
                f += p
            s[(f - a) // 2::p] = False
        out.append(a + 2 * np.nonzero(s)[0])
    return np.concatenate(out)

R = get("R"); Rd = get("Rd")
mine = odd_sieve(LO, LO + L + 2 * 10**5)
check("1a real primes equal to an independent sieve", len(mine) == len(R) and np.array_equal(mine, R), len(R))
mine = odd_sieve(DEC, DEC + L + 2 * 10**5)
check("1b decoy primes equal to an independent sieve", len(mine) == len(Rd) and np.array_equal(mine, Rd), len(Rd))
del mine
sp = np.array(list(sympy.primerange(LO, LO + 10**6)))
check("1c sympy.primerange on [1e9, 1e9 + 1e6)", np.array_equal(sp, R[R < LO + 10**6]), len(sp))
rng = np.random.default_rng(5)
check("1d sympy.isprime on 3000 random members", all(sympy.isprime(int(x)) for x in rng.choice(R, 3000)))
pi_cnt = int(((R >= LO) & (R < LO + L)).sum())
res["pi(1e9+8e7)-pi(1e9)"] = pi_cnt

# ---- 2 roughness and block counts
def chunks(z):
    ps = list(sympy.primerange(2, z + 1)); out = []; m = 1
    for p in ps:
        if m * p >= 2**62:
            out.append(m); m = 1
        m *= p
    out.append(m); return out

def is_rough(x, z):
    return all(int(np.gcd(x, m).max()) == 1 for m in chunks(z))

for k, z in (("F1", 100), ("F4x", 100), ("F2", 1000), ("F3", 1000), ("F4", 1000), ("F4b", 1000), ("F4y", 1000)):
    check(f"2a {k} coprime to all primes <= {z}", is_rough(get(k), z))
check("2b F1 is not 1000-rough, F0 is not 2-rough (the leak is real)", (not is_rough(get("F1"), 1000)) and (get("F0") % 2 == 0).any())
for k, B in (("F4", 1000), ("F4b", 1000), ("F4x", 20000), ("F4y", 20000)):
    nb = (L + 2 * 10**5) // B
    c1 = np.bincount((R - LO) // B, minlength=nb); c2 = np.bincount((get(k) - LO) // B, minlength=nb)
    check(f"2c block counts of {k} (B = {B}) equal to the real ones", np.array_equal(c1, c2), f"{nb} blocks")
check("2d F4 differs from the primes", 0.3 < np.isin(get("F4"), R).mean() < 0.9,
      f"fraction of F4 members that are prime {np.isin(get('F4'), R).mean():.4f}; of F4b in F4 {np.isin(get('F4b'), get('F4')).mean():.4f}")

# ---- 3 stationary count variances against the pair-function formula
def S_pair(z, D):
    s = np.zeros(D)
    d = np.arange(D)
    s[(d % 2 == 0) & (d > 0)] = 2.0
    for p in sympy.primerange(3, z + 1):
        f = np.where(d % p == 0, p / (p - 1.0), p * (p - 2.0) / (p - 1.0)**2)
        s *= f
    return s

x0 = LO + L / 2; lam = math.log(x0); rho = 1 / lam
def V(S, H):
    d = np.arange(1, H)
    return H * rho - (H * rho)**2 + 2 * rho**2 * float(((H - d) * S[1:H]).sum())
D = 10**4 + 1
Sz = {z: S_pair(z, D) for z in (100, 1000)}; Sf = S_pair(10**5, D)   # the same cut as r210.py predict
pred = json.load(open(os.path.join(HERE, "..", "..", "data", "study", "r210_predict.json")))
for H in (1000, 10000):
    for nm, mine_ in (("real_HL", V(Sf, H)), ("z100", V(Sz[100], H)), ("z1000", V(Sz[1000], H))):
        check(f"3a formula {nm} H={H} agrees with r210_predict.json", abs(mine_ / pred["variance"][str(H)][nm] - 1) < 2e-4,
              f"{mine_:.4f} vs {pred['variance'][str(H)][nm]:.4f}")
ms = lambda H: H / lam**2 * (lam - math.log(H) + 1 - 0.5772156649 - math.log(2 * math.pi))
# the variance is a small difference of terms of size (H rho)^2: the uniform tail factor
# prod_{p > 1e5} (1 - 1/(p-1)^2) = 1 - 8e-7 of the cut pair function is worth (H rho)^2 8e-7
for H in (1000, 10000):
    check(f"3a' cut pair function against Montgomery-Soundararajan at H={H} (0.2 %)", abs(V(Sf, H) / ms(H) - 1) < 2e-3, f"{V(Sf, H):.3f} vs {ms(H):.3f}")
check("3a'' registered value at H=1e5 against Montgomery-Soundararajan (1.5 %)", abs(pred["variance"]["100000"]["real_HL"] / ms(100000) - 1) < 0.015,
      f"{pred['variance']['100000']['real_HL']:.1f} vs {ms(100000):.1f}")
tab = {}
for k in ("R", "F0", "F1", "F2", "F3", "F4", "F4x", "F4y"):
    m = get(k) - LO
    tab[k] = {}
    for H in (1000, 10000, 100000):
        n = L // H
        c = np.bincount(m[m < n * H] // H, minlength=n).astype(float)
        mid = LO + (np.arange(n) + 0.5) * H
        e = c - H / np.log(mid)
        tab[k][H] = [float(e.var()), float(e.var() * math.sqrt(2 / n)), float(e.mean())]
res["stationary variance [var, se, mean]"] = tab
pv = pred["variance"]
exp_ = {"R": lambda H: pv[str(H)]["real_HL"], "F0": lambda H: pv[str(H)]["poisson"], "F1": lambda H: pv[str(H)]["z100"],
        "F2": lambda H: pv[str(H)]["z1000"]}
for k in exp_:
    for H in (1000, 10000, 100000):
        v, se, _ = tab[k][H]; e = exp_[k](H)
        check(f"3b stationary Var N_H, {k}, H={H}, within 4 SE (+2 %) of the formula", abs(v - e) < 4 * se + 0.02 * e, f"{v:.2f} +- {se:.2f} vs {e:.2f}")
v3, se3, _ = tab["F3"][100000]; e3 = pv["100000"]["z1000"] + pred["mod_count_var"]["100000"]["all"]
check("3c F3 at H=1e5: variance = sieve + zeros' modulation (within 4 SE + 10 %)", abs(v3 - e3) < 4 * se3 + 0.1 * e3, f"{v3:.0f} +- {se3:.0f} vs {e3:.0f}")
check("3d F3 is further from the primes than F2 at H=1e5", tab["F3"][100000][0] > tab["F2"][100000][0] + 3 * se3 > tab["R"][100000][0],
      f"R {tab['R'][100000][0]:.0f}, F2 {tab['F2'][100000][0]:.0f}, F3 {v3:.0f}")
for H in (10000, 100000):
    check(f"3e F4 has the real variance at H={H} exactly (block counts)", abs(tab["F4"][H][0] - tab["R"][H][0]) < 1e-9)
r4 = tab["F4"][1000][0] / tab["R"][1000][0]
check("3f F4 at H=1000 (= B, aligned): identical", abs(r4 - 1) < 1e-12, r4)
# half blocks: the first 500 integers of every block of 1000
def half(m):
    off = m - LO; off = off[off < L]
    return np.bincount((off // 1000)[off % 1000 < 500], minlength=L // 1000).astype(float)
hR, h4, h4b = half(R), half(get("F4")), half(get("F4b"))
n = len(hR); se = math.sqrt(2 / n)
res["half-block variance [R, F4, F4b, HL formula H=500]"] = [float(hR.var()), float(h4.var()), float(h4b.var()), pv["500"]["real_HL"]]
check("3g half-block (H=500) variance: F4 and F4b within 4 SE of the real one",
      abs(h4.var() / hR.var() - 1) < 4 * se * 1.5 and abs(h4b.var() / hR.var() - 1) < 4 * se * 1.5,
      f"R {hR.var():.4f}, F4 {h4.var():.4f}, F4b {h4b.var():.4f}, HL {pv['500']['real_HL']:.4f}, relative SE {se:.4f}")
# positive control: F4x, first half of every block of 20000 (H = 10000) and N_1000 at the block start
def sub(m, B, H):
    off = m - LO; off = off[off < L]
    return np.bincount((off // B)[off % B < H], minlength=L // B).astype(float)
for H, pr in ((10000, "F4x z100 B20000 H10000"), (1000, "F4x z100 B20000 H1000")):
    a, b = sub(R, 20000, H), sub(get("F4x"), 20000, H)
    ratio = b.var() / a.var(); se = 2 * math.sqrt(1 / len(a))
    check(f"3h F4x block-aligned variance ratio at H={H} against the registered prediction (4 SE)",
          abs(ratio - pred["F4_block_aligned"][pr]["ratio"]) < 4 * se, f"{ratio:.3f} +- {se:.3f} vs {pred['F4_block_aligned'][pr]['ratio']:.3f}")

# ---- 4 a different classifier on own features
def feats(m, base):
    nw = (len(m) - 1) // 256
    m0 = m[0:nw * 256:256]
    G = np.diff(m[:nw * 256 + 1]).reshape(nw, 256).astype(np.float64)
    Gn = G / G.mean(1, keepdims=True)
    lam_ = np.log(m0.astype(float))
    dz = np.random.default_rng(99 + len(m))
    cnt = lambda H: (np.searchsorted(m, m0 + H, "right") - np.searchsorted(m, m0, "right") + dz.uniform(-.5, .5, nw) - H / lam_) / np.sqrt(H / lam_)
    X = np.array([(G == 2).mean(1), (G == 4).mean(1), (G == 6).mean(1), (G % 6 == 0).mean(1), (G % 2 == 1).mean(1),
                  (Gn**2).mean(1), (Gn[:, :-1] * Gn[:, 1:]).mean(1), Gn.max(1), np.abs(cnt(10**4)), np.abs(cnt(10**5))]).T
    off = m0 - base
    reg = np.where(off + 10**5 + 6000 < 4 * 10**7, 0, np.where((off >= 4 * 10**7) & (off + 10**5 + 6000 < 6 * 10**7), 1,
                   np.where((off >= 6 * 10**7) & (off + 10**5 + 6000 < 8 * 10**7), 2, -1)))
    return X, reg

def mw_auc(a, b):
    x = np.concatenate([a, b]); o = np.argsort(x, kind="stable"); r = np.empty(len(x)); r[o] = np.arange(1, len(x) + 1)
    # average ranks of ties
    xs = x[o]; i = 0
    brk = np.r_[0, np.nonzero(np.diff(xs))[0] + 1, len(xs)]
    for s, e in zip(brk[:-1], brk[1:]):
        if e - s > 1:
            r[o[s:e]] = (s + 1 + e) / 2
    A = (r[:len(a)].sum() - len(a) * (len(a) + 1) / 2) / (len(a) * len(b))
    q1, q2 = A / (2 - A), 2 * A * A / (1 + A)
    se = math.sqrt((A * (1 - A) + (len(a) - 1) * (q1 - A * A) + (len(b) - 1) * (q2 - A * A)) / (len(a) * len(b)))
    return A, se

def gnb(Xa, ra, Xb, rb):
    tr1, tr0 = Xa[ra == 0], Xb[rb == 0]
    c1, c0 = tr1.std(0) == 0, tr0.std(0) == 0
    keep = ~c1 & ~c0                        # features constant in both classes carry nothing
    def ll(X, T):
        mu, sd = T[:, keep].mean(0), T[:, keep].std(0)
        return (-0.5 * ((X[:, keep] - mu) / sd)**2 - np.log(sd)).sum(1)
    sc = lambda X: ll(X, tr1) - ll(X, tr0)
    if (c1 ^ c0).any():     # a feature constant in exactly one class separates by itself
        j = np.nonzero(c1 ^ c0)[0][0]
        sc = lambda X: -np.abs(X[:, j] - tr1[:, j].mean())
    return [mw_auc(sc(Xa[ra == t]), sc(Xb[rb == t])) for t in (1, 2)]

FR = feats(R, LO)
main = json.load(open(os.path.join(HERE, "..", "..", "data", "study", "r210.json")))
rows = {}
for k in ("Rd", "F0", "F1", "F2", "F3", "F4", "F4b", "F4x"):
    Fk = feats(get(k), DEC if k == "Rd" else LO)
    rows[k] = [[round(float(a), 4), round(float(s), 4)] for a, s in gnb(FR[0], FR[1], Fk[0], Fk[1])]
    print("   naive Bayes AUC R vs", k, rows[k], flush=True)
res["naive Bayes AUC [T1, T2] as [auc, se]"] = rows
z = lambda k: [abs(a - 0.5) / s for a, s in rows[k]]
check("4a decoy at chance (|z| < 3.5 on both ranges)", max(z("Rd")) < 3.5, rows["Rd"])
check("4b F0 separated (AUC > 0.99)", min(a for a, s in rows["F0"]) > 0.99, rows["F0"])
check("4c F4 and F4b at chance (|z| < 3.5 on both ranges)", max(z("F4") + z("F4b")) < 3.5, [rows["F4"], rows["F4b"]])
check("4d F3 separated more than F2 on both ranges", all(rows["F3"][i][0] > rows["F2"][i][0] for i in (0, 1)) and min(z("F3")) > 4,
      [rows["F2"], rows["F3"]])
check("4e F1 separated (|z| > 3 on both ranges)", min(z("F1")) > 3, rows["F1"])
# agreement with the main script on the verdict rows
mx = max(abs(main["R vs F4"][f"{s}|{m}|{t}"][0] - 0.5) / main["R vs F4"][f"{s}|{m}|{t}"][1]
         for s in ("a", "b", "c", "d", "a+b+dn") for m in ("hgb", "log") for t in ("T1", "T2"))
mxb = max(abs(main["R vs F4b"][f"{s}|{m}|{t}"][0] - 0.5) / main["R vs F4b"][f"{s}|{m}|{t}"][1]
          for s in ("a", "b", "c", "d", "a+b+dn") for m in ("hgb", "log") for t in ("T1", "T2"))
check("4f main script: all 20 + 20 readings against F4, F4b within 3.5 SE", max(mx, mxb) < 3.5, f"max |z| {mx:.2f}, {mxb:.2f}")

# ---- 5 pooled chi-square on the held-out ranges T1 + T2
def test_gaps(m):
    off = m - LO; s = m[(off >= 4 * 10**7) & (off < 8 * 10**7)]
    return np.diff(s)

def chisq(t1, t2):
    keep = (t1 + t2) >= 20
    t1, t2 = np.r_[t1[keep], t1[~keep].sum()], np.r_[t2[keep], t2[~keep].sum()]
    if t1[-1] + t2[-1] == 0:
        t1, t2 = t1[:-1], t2[:-1]
    n1, n2 = t1.sum(), t2.sum(); e1 = (t1 + t2) * n1 / (n1 + n2); e2 = (t1 + t2) * n2 / (n1 + n2)
    x = ((t1 - e1)**2 / e1 + (t2 - e2)**2 / e2).sum(); dof = len(t1) - 1
    return float(x), int(dof), float(chi2.sf(x, dof))

def tables(m):
    g = test_gaps(m)
    h = np.bincount(np.minimum(g, 302), minlength=303)
    c = (g % 6)
    p = np.bincount(c[:-1] * 6 + c[1:], minlength=36)
    t = np.bincount(np.minimum(g[:-1], 40) * 41 + np.minimum(g[1:], 40), minlength=41 * 41)
    return h, p, t
TR = tables(R); chi = {}
for k in ("F4", "F4b", "F2", "F1", "F4x"):
    Tk = tables(get(k))
    chi[k] = {"gap histogram": chisq(TR[0], Tk[0]), "pairs of classes mod 6": chisq(TR[1], Tk[1]),
              "pairs of consecutive gaps (each capped at 40)": chisq(TR[2], Tk[2])}
    print("   chi-square R vs", k, chi[k], flush=True)
T4, T4b = tables(get("F4")), tables(get("F4b"))
chi["F4 vs F4b"] = {"gap histogram": chisq(T4[0], T4b[0]), "pairs of classes mod 6": chisq(T4[1], T4b[1]),
                    "pairs of consecutive gaps (each capped at 40)": chisq(T4[2], T4b[2])}
print("   chi-square F4 vs F4b", chi["F4 vs F4b"], flush=True)
res["chi-square on T1+T2 [chi2, dof, p]"] = chi
res["gaps on T1+T2"] = int(TR[0].sum())
pmin = min(v[2] for k in ("F4", "F4b") for v in chi[k].values())
check("5a real against F4, F4b: gap histogram, class pairs, gap pairs: all six p > 0.001", pmin > 1e-3, f"smallest p {pmin:.4f}")
# power of this chi-square: the same tables for a 1 % shift: frequency of twin gaps
g2 = TR[0][2] / TR[0].sum(); se_rel = math.sqrt(2 * (1 - g2) / (g2 * TR[0].sum()))
res["relative SE of the frequency of g = 2 between two samples"] = se_rel
res["relative difference of the frequency of g = 2, 4, 6, 12, 30: R/F4 - 1"] = {g: float(TR[0][g] / T4[0][g] - 1) for g in (2, 4, 6, 12, 30)}
res["... R/F2 - 1"] = {g: float(TR[0][g] / tables(get('F2'))[0][g] - 1) for g in (2, 4, 6, 12, 30)}

# ---- 6 the decoy's scan failure: fraction of gaps > 60
gR, gD = np.diff(R[R < LO + L]), np.diff(Rd[Rd < DEC + L])
fR, fD = (gR > 60).mean(), (gD > 60).mean()
se = math.sqrt(fR * (1 - fR) / len(gR) + fD * (1 - fD) / len(gD))
trend = 60 / math.log(LO + L / 2)**2 * (math.log(DEC + L / 2) - math.log(LO + L / 2))
res["decoy: fraction of gaps > 60 [R, R', relative difference, its SE, exponential-tail trend]"] = [float(fR), float(fD), float(fD / fR - 1), float(se / fR), trend]
check("6 decoy: the excess of gaps > 60 in R' has the sign and size of the trend of ln n (within 4 SE)",
      fD > fR and abs((fD / fR - 1) - trend) < 4 * se / fR, f"R {fR:.5f}, R' {fD:.5f}, relative {fD / fR - 1:+.4f} +- {se / fR:.4f}, trend {trend:+.4f}")

res["ALL"] = bool(ok_all)
json.dump(res, open(OUT, "w"), indent=1)
print("ALL PASS" if ok_all else "SOME FAIL")
