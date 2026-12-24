#!/usr/bin/env python3
# Referee of 9yy (R4), 10b (congruence rule), 10c ((1,5) cross term) on cell A = [300000,400000).
import math, numpy as np, gmpy2
from sympy import primerange
x1, x2 = 300000, 400000
xc = math.sqrt(x1 * x2)
P_all = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64)
N = len(P_all); pset = set(P_all.tolist())
c1 = P_all[P_all % 8 == 1]; c5 = P_all[P_all % 8 == 5]
print("N", N, "class 1 mod 8:", len(c1), "class 5 mod 8:", len(c5))
kmax = int(5.6 * xc) + 1
sieve = np.ones(kmax + 1, dtype=bool)
for q in primerange(2, math.isqrt(kmax) + 1):
    sieve[q * q::q * q] = False
def kband(lo, hi, step=1):
    a, b = int(lo * xc), int(hi * xc)
    ks = np.array([k for k in range(a | 1, b + 1, 2) if sieve[k]], dtype=np.int64)
    return ks[::step]
rng = np.random.default_rng(11)

# ---------- (5) R4 for class p = 1 mod 8, r in [0.8,1.0) and [1.0,1.27), pooled k mod 4, 1-in-4 subsample
def colsums(karr, primes, ng=16):
    grp = np.arange(len(primes)) % ng
    plist = primes.tolist()
    G = np.zeros((len(karr), ng)); Pg = np.zeros((len(karr), ng))
    for i, k in enumerate(karr.tolist()):
        for j, p in enumerate(plist):
            if p == k: continue
            G[i, grp[j]] += gmpy2.jacobi(p, k); Pg[i, grp[j]] += 1
    return G, Pg
def D4_mine(S, P): return S**4 - 6 * P * S**2 + 8 * S**2 + 3 * P**2 - 6 * P
def D4_note(S, P): return S**4 + 3 * P**2 - 10 * P - 6 * (P - 2) * S**2
# brute-force check of the D4 formula on random +-1 vectors
for P in (4, 5, 7):
    x = rng.choice([-1, 1], P); S = x.sum()
    import itertools
    bf = sum(x[a] * x[b] * x[c] * x[d] for a, b, c, d in itertools.permutations(range(P), 4))
    print("P=%d brute D4=%d  mine=%d  note=%d" % (P, bf, D4_mine(S, P), D4_note(S, P)))
def R4_stats(G, Pg, B=200):
    S = G.sum(1); P = Pg.sum(1)
    V = np.mean((S**2 - P) / P)
    r4m = np.mean(D4_mine(S, P) / P**2) - 3 * V**2
    r4n = np.mean(D4_note(S, P) / P**2) - 3 * V**2
    # group bootstrap (unweighted approximation: resample groups, recompute S, use P as count of chosen primes; weights make
    # the exact D4 formula weighted; we use the simple resampled-sum version with multiplicities w and the independent-sign
    # baselines W2 = sum w^2, W4 = sum w^4, S3 = sum w^3 chi -> D4_w per the cycle formula)
    vals = []
    for b in range(B):
        w = np.bincount(rng.integers(0, 16, 16), minlength=16).astype(float)
        Sw = G @ w; W2 = Pg @ (w**2); W4 = Pg @ (w**4); S3 = G @ (w**3)
        D4w = Sw**4 - 6 * (W2 * Sw**2 - 2 * Sw * S3 + 2 * W4 - W2**2) - 3 * (W2**2 - W4) - 4 * (Sw * S3 - W4) - W4
        Vw = np.mean((Sw**2 - W2) / W2)
        vals.append(np.mean(D4w / W2**2) - 3 * Vw**2)
    return V, r4m, r4n, np.std(vals)
for lo, hi in ((0.8, 1.0), (1.0, 1.27)):
    ks = kband(lo, hi, 4)
    for name, pr in (("1 mod 8", c1), ("5 mod 8", c5)):
        G, Pg = colsums(ks, pr)
        V, r4m, r4n, se = R4_stats(G, Pg)
        print("R4 band [%.2f,%.2f) class %s: V=%.3f R4(cycle formula)=%.3f R4(note formula)=%.3f +- %.3f  (claimed 1mod8: 0.49/0.51 +- 0.08; 5mod8 ~ -0.035)  n_k=%d" % (lo, hi, name, V, r4m, r4n, se, len(ks)))

# ---------- (3) 10b congruence rule: count core-1 shifts |k - b p| = 4 m^2 at b = 3, 5 per k mod 4
sqset = set(m * m for m in range(1, 2000))
def core1_counts(ks, b):
    out = np.zeros(len(ks), dtype=int)
    for i, k in enumerate(ks.tolist()):
        for p in P_all.tolist():
            n = abs(k - b * p)
            if n in sqset: out[i] += 1
    return out
for b, lo, hi in ((5, 4.5, 5.5), (3, 2.7, 3.4)):
    ks = kband(lo, hi, 40)
    cnt = core1_counts(ks, b)
    for c in (1, 3):
        sel = ks % 4 == c
        print("b=%d band [%.1f,%.1f) k=%d mod 4: mean core-1 count %.2f, max %d, n_k %d" % (b, lo, hi, c, cnt[sel].mean(), cnt[sel].max(), sel.sum()))
# algebra: b odd, p = 1 mod 4: k = b p +- 4 m^2 == b (mod 4). b even: n odd, |n| = m^2 odd: k = b p +- m^2, exists for both classes mod 4.
ks = kband(3.6, 4.3, 40); cnt = core1_counts(ks, 4)
for c in (1, 3):
    sel = ks % 4 == c
    print("b=4 band [3.6,4.3) k=%d mod 4: mean core-1 count %.2f (even b families exist: not 'only odd b')" % (c, cnt[sel].mean()))

# ---------- (4) 10c cross term (1,5), class k = 1 mod 4, peak band [0.9, 1.1]
ks = kband(0.9, 1.1, 1); ks = ks[ks % 4 == 1]
mmax = math.isqrt(x2 - x1) + 2
def shift_counts(ks, c):
    out = np.zeros(len(ks), dtype=int)
    for m in range(2, mmax, 2):
        s = c * m * m
        for sign in (1, -1):
            cand = ks + sign * s
            ok = (cand >= x1) & (cand < x2)
            idx = np.nonzero(ok)[0]
            if len(idx):
                hits = np.fromiter((v in pset for v in cand[idx].tolist()), dtype=bool, count=len(idx))
                out[idx[hits]] += 1
    return out
n1 = shift_counts(ks, 1); n5 = shift_counts(ks, 5)
sym5 = np.array([gmpy2.jacobi(5, int(k)) for k in ks.tolist()], dtype=float)
cross_exact = 2 * np.mean(sym5 * n1 * n5) / N
own1 = np.mean(n1 * (n1 - 1.0)) / N
print("cell A class1: own_1 exact %.4f (claimed 0.3176); cross(1,5) exact %.4f (claimed -0.0684)" % (own1, cross_exact))
# independent local model for cross(1,5): A_c^s(k) = sum_{m even} 2/ln(k + s c m^2); factor at q=5: E[(k/5) F5^{1,s} 5/4] = -25/96;
# other odd q: 1 + (q/(q+1)) (5 s s'/q)/(q-1)^2
def A(ks, c, sign):
    out = np.zeros(len(ks))
    for m in range(2, mmax, 2):
        cand = ks + sign * c * m * m
        ok = (cand >= x1) & (cand < x2)
        out[ok] += 2.0 / np.log(cand[ok])
    return out
A1p, A1m, A5p, A5m = A(ks, 1, 1), A(ks, 1, -1), A(ks, 5, 1), A(ks, 5, -1)
qs = [q for q in primerange(3, 200000) if q != 5]
def E_prod(ss):
    f = 1.0
    for q in qs:
        chi = gmpy2.jacobi(5 * ss, q)
        f *= 1 + (q / (q + 1.0)) * int(chi) / (q - 1.0) ** 2
    return f
Es, Eo = E_prod(1), E_prod(-1)
f5 = -25.0 / 96
model = 2 * f5 * np.mean((A1p * A5p + A1m * A5m) * Es + (A1p * A5m + A1m * A5p) * Eo) / N
print("cross(1,5) independent local model = %.4f (fork model -0.0675)" % model)
# selection rule check: cross(1,2) should vanish for class 1
n2 = shift_counts(ks, 2); sym2 = np.array([gmpy2.jacobi(2, int(k)) for k in ks.tolist()], dtype=float)
print("cross(1,2) exact %.4f (selection rule: ~0; fork -0.0034 +- 0.0067)" % (2 * np.mean(sym2 * n1 * n2) / N))
