import numpy as np, math, sys, json
from sympy import primerange
tag = sys.argv[1]; x1, x2 = int(sys.argv[2]), int(sys.argv[3])
d = np.load(f"sums_{tag}.npz"); ks, Bg, ng, Np1, Nm1, primes, gg, cores, xc = [d[k] for k in ("ks", "Bg", "ng", "Nplus1", "Nminus1", "primes", "gg", "cores", "xc")]
Bg = Bg.astype(np.float64); ng = ng.astype(np.float64); NC, G2, K = Bg.shape; G = G2 // 2; N = len(primes)
Ngrp = np.bincount(gg, minlength=G2).astype(float)
cores = list(cores); r = ks / float(xc)
# identity check: B_1 = N1+ + (-1/k) N1-
B1 = Bg[0].sum(axis=0); chi = np.where(ks % 4 == 1, 1, -1)
print("identity max|B_1 - (N1+ + (-1/k) N1-)| =", np.abs(B1 - (Np1 + chi * Nm1)).max(), "; k=3 mod 4 square shifts:", int((Np1 + Nm1)[ks % 4 == 3].sum()))
rng = np.random.default_rng(7); B = 300
W16 = np.vstack([np.ones((1, G)), rng.multinomial(G, np.ones(G) / G, size=B).astype(float)])
W = np.repeat(W16, 2, axis=1)       # weight per 32-group (both prime classes share the group weight)
def stat(w, Bsub, nsub, Ball, nall):
    """mean over k of (Bsub^2 - diag_sub)/P with P from all primes; Bsub = weighted subset sum."""
    Sb = w @ Bsub; base = (w ** 2) @ nsub; P = w @ nall
    return ((Sb ** 2 - base) / P).mean()
def boot(fn):
    v = np.array([fn(W[b]) for b in range(B + 1)]); return v[0], v[1:].std()
Ball = Bg.sum(axis=0); nall = ng.sum(axis=0)       # (G2, K)
res = {}
for cls in (1, 3):
    m = ks % 4 == cls; out = {}
    out["V"] = boot(lambda w: stat(w, Ball[:, m], nall[:, m], Ball[:, m], nall[:, m]))
    def cum(cs):
        idx = [cores.index(c) for c in cs]
        return boot(lambda w: stat(w, Bg[idx][:, :, m].sum(axis=0), ng[idx][:, :, m].sum(axis=0), Ball[:, m], nall[:, m]))
    out["own_c1"] = cum([1]); out["cum_c<=2"] = cum([1, 2]); out["cum_c<=10"] = cum([c for c in cores if c <= 10]); out["cum_c<=30"] = cum(cores)
    # complement own term (all cores >= 2 incl. rest) and cross term 2 B1 (S - B1)/P
    out["own_rest"] = boot(lambda w: stat(w, Ball[:, m] - Bg[0][:, m], nall[:, m] - ng[0][:, m], Ball[:, m], nall[:, m]))
    def cross(w):
        S = w @ Ball[:, m]; b1 = w @ Bg[0][:, m]; P = w @ nall[:, m]
        return (2 * b1 * (S - b1) / P).mean()
    out["cross_c1_rest"] = boot(cross)
    # per-core own terms for c <= 10
    for c in [c for c in cores if c <= 10]:
        i = cores.index(c); out[f"own_c{c}"] = boot(lambda w, i=i: stat(w, Bg[i][:, m], ng[i][:, m], Ball[:, m], nall[:, m]))
    res[cls] = out
    print(f"--- k = {cls} mod 4 (K = {m.sum()}) ---")
    for key, (v, se) in out.items(): print("  %-12s %+.4f ± %.4f" % (key, v, se))
m1 = ks % 4 == 1
print("V_1 - V_3 = %+.4f ; own c=1 share = %.1f %%" % (res[1]["V"][0] - res[3]["V"][0], 100 * res[1]["own_c1"][0] / (res[1]["V"][0] - res[3]["V"][0])))
# PNT/HL-derived own c=1 term for k = 1 mod 4
k1 = ks[m1]; mm = np.arange(2, int(math.sqrt(x2 - x1)) + 2, 2); E1 = np.zeros(len(k1))
for a in mm:
    v = k1 + a * a; ok = v < x2; E1[ok] += 2 / np.log(v[ok]); v = k1 - a * a; ok = v >= x1; E1[ok] += 2 / np.log(v[ok])
F = 1.0
for q in primerange(5, 200000):
    if q % 4 == 1: F *= 1 + 1 / (q - 1) ** 2
N1 = (Np1 + Nm1)[m1]; P = float(N)
print("c=1 derived: E[N1] PNT %.2f (actual %.2f); HL variance factor (q = 1 mod 4) %.4f; derived own term %.4f; exact from counts %.4f; actual excess var/mean^2 %.4f (Poisson %.4f)" % (
    E1.mean(), N1.mean(), F, np.mean(E1 ** 2) * F / P, np.mean((N1 ** 2 - N1) / P), N1.var() / N1.mean() ** 2, 1 / N1.mean()))
# fourth order per prime class (rough: k-block jackknife over 20 blocks)
c = np.load(f"cols_{tag}.npz"); S1, S5 = c["S1"].astype(float), c["S5"].astype(float)
n1 = ng[:, 1::2, :].sum(axis=(0, 1)); n5 = ng[:, 0::2, :].sum(axis=(0, 1))
B1c = Bg[0, 1::2, :].sum(axis=0)
def R4(S, P):
    V = ((S ** 2 - P) / P); D4 = S ** 4 - (6 * P - 8) * S ** 2 + 3 * P ** 2 - 6 * P
    return (D4 / P ** 2).mean() - 3 * V.mean() ** 2
def jack(fn, *arrs, nb=20):
    full = fn(*arrs); idx = np.arange(len(arrs[0])) % nb
    vals = np.array([fn(*[a[idx != b] for a in arrs]) for b in range(nb)])
    return full, math.sqrt((nb - 1) / nb * ((vals - vals.mean()) ** 2).sum())
for cls, S, P in ((1, S1, n1), (5, S5, n5)):
    for kc, m in (("k=1mod4", m1), ("k=3mod4", ~m1), ("all k", np.ones(K, bool))):
        v, se = jack(R4, S[m], P[m]); print("R4 class p=%d mod 8, %s: %+.4f ± %.4f (k-jackknife, rough)" % (cls, kc, v, se))
v, se = jack(R4, B1c[m1], n1[m1]); print("R4-type statistic of the c=1 part alone (p = 1 mod 8, k = 1 mod 4): D4(B1)/P^2 = %+.5f ± %.5f" % (jack(lambda S, P: (((S ** 4 - (6 * P - 8) * S ** 2 + 3 * P ** 2 - 6 * P) / P ** 2)).mean(), B1c[m1], n1[m1])))
# P6: top-20 |S1| columns
top = np.argsort(-np.abs(S1))[:20]
print("top-20 |S^(1)| columns: k mod 8 counts", {int(t): int((ks[top] % 8 == t).sum()) for t in (1, 3, 5, 7)}, "; values", [(int(ks[t]), int(S1[t]), int(n1[t])) for t in top[:8]])
print("mean |S^(1)| %.2f, sqrt(P1) %.2f" % (np.abs(S1).mean(), math.sqrt(n1.mean())))
json.dump({str(k): {kk: list(vv) for kk, vv in v.items()} for k, v in res.items()}, open(f"analysis_{tag}.json", "w"), indent=1)
