#!/usr/bin/env python3
# Referee of KNOTS 10a (own code): cell [450000,600000), p = 1 mod 4; odd squarefree k, r = k/x_c in [0.9,1.1].
# (1) N_1(k) = #{p : |p-k| perfect square}; own_1 = E_k[N_1^2 - N_1]/P, per class k mod 4.
# (2) HL derivation of own_1 without fitted constants.
# (3) V_1, V_3 by direct Jacobi sums on a 1-in-5 subsample, 16-group prime bootstrap.
import sys, math, numpy as np, gmpy2
from sympy import primerange, factorint
x1, x2 = 450000, 600000
xc = math.sqrt(x1 * x2)
P_all = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64)
N = len(P_all); print("N primes 1 mod 4:", N, "xc", xc)
pset = set(P_all.tolist())
klo, khi = int(0.9 * xc), int(1.1 * xc)
# odd squarefree k
sieve = np.ones(khi + 1, dtype=bool)
for q in primerange(2, int(math.isqrt(khi)) + 1):
    sieve[q * q::q * q] = False
ks = np.array([k for k in range(klo | 1, khi + 1, 2) if sieve[k]], dtype=np.int64)
k1 = ks[ks % 4 == 1]; k3 = ks[ks % 4 == 3]
print("K1", len(k1), "K3", len(k3))
mmax = math.isqrt(x2 - x1) + 1
sq = np.array([m * m for m in range(1, mmax + 1)], dtype=np.int64)

def N1(karr):
    out = np.zeros(len(karr), dtype=np.int64)
    for s in sq:
        for sign in (1, -1):
            cand = karr + sign * s
            ok = (cand >= x1) & (cand < x2)
            idx = np.nonzero(ok)[0]
            if len(idx):
                hits = np.fromiter((c in pset for c in cand[idx].tolist()), dtype=bool, count=len(idx))
                out[idx[hits]] += 1
    return out

n1_1 = N1(k1); n1_3 = N1(k3)
own1_1 = np.mean(n1_1 * (n1_1 - 1.0)) / N
own1_3 = np.mean(n1_3 * (n1_3 - 1.0)) / N
print("exact own_1 class1 = %.4f  (claimed 0.3093); mean N1 = %.3f (claimed 40.52)" % (own1_1, n1_1.mean()))
print("exact own_1 class3 = %.4f ; max N1 class3 = %d (claimed 0)" % (own1_3, n1_3.max()))
# k-jackknife-style s.e. of own1 (over k; primes fixed) just for scale
se_k = np.std(n1_1 * (n1_1 - 1.0)) / N / math.sqrt(len(k1))
print("k-s.e. of own_1 (k scatter only): %.4f" % se_k)

# ---- (2) HL derivation. A_s(k) = sum_{m even, k+s m^2 in cell} 2/ln(k + s m^2)  (density of primes 1 mod 4 among numbers 1 mod 4)
def A_counts(karr):
    Ap = np.zeros(len(karr)); Am = np.zeros(len(karr))
    for m in range(2, mmax + 1, 2):
        s = m * m
        c = karr + s; ok = (c >= x1) & (c < x2); Ap[ok] += 2.0 / np.log(c[ok])
        c = karr - s; ok = (c >= x1) & (c < x2); Am[ok] += 2.0 / np.log(c[ok])
    return Ap, Am
Ap, Am = A_counts(k1)
EN = np.mean(Ap + Am)
print("PNT E N1 = %.3f (claimed 40.49)" % EN)
# local factors: E_q(s,s') = 1 + (q/(q+1)) * (ss'/q) / (q-1)^2, (ss'/q) = 1 if s=s' else (-1/q)
qs = [q for q in primerange(3, 200000)]
def prod_factor(same):
    f = 1.0
    for q in qs:
        chi = 1 if same else (1 if q % 4 == 1 else -1)
        f *= 1 + (q / (q + 1.0)) * chi / (q - 1.0) ** 2
    return f
F_same = prod_factor(True); F_opp = prod_factor(False)
F_sym_naive = 1.0
for q in qs:
    if q % 4 == 1: F_sym_naive *= 1 + 1.0 / (q - 1) ** 2
print("factor q=1mod4 only, no q|k correction: %.4f (claimed 1.0790)" % F_sym_naive)
print("E_q products: same-sign %.4f, opposite-sign %.4f" % (F_same, F_opp))
derived_full = np.mean(Ap**2 * F_same + Am**2 * F_same + 2 * Ap * Am * F_opp) / N
derived_fork = EN**2 * F_sym_naive / N
derived_fork2 = np.mean((Ap + Am)**2) * F_sym_naive / N
print("derived own_1: full local model %.4f ; fork recipe (E N)^2 x 1.079 / P = %.4f ; E[(A+ + A-)^2] x 1.079 / P = %.4f ; exact %.4f" % (derived_full, derived_fork, derived_fork2, own1_1))

# ---- (3) V_1, V_3 by direct Jacobi sums, 1-in-5 subsample, 16-group bootstrap
rng = np.random.default_rng(7)
grp = np.arange(N) % 16
def colsums(karr):
    G = np.zeros((len(karr), 16)); Pg = np.zeros((len(karr), 16))
    plist = P_all.tolist()
    for i, k in enumerate(karr.tolist()):
        row = np.zeros(16); cnt = np.zeros(16)
        for j, p in enumerate(plist):
            if p == k: continue
            row[grp[j]] += gmpy2.jacobi(p, k); cnt[grp[j]] += 1
        G[i] = row; Pg[i] = cnt
    return G, Pg
def V_boot(G, Pg, B=200):
    S = G.sum(1); P = Pg.sum(1)
    V0 = np.mean((S**2 - P) / P)
    vals = []
    for b in range(B):
        w = np.bincount(rng.integers(0, 16, 16), minlength=16).astype(float)
        Sw = G @ w; W2 = Pg @ (w**2)
        vals.append(np.mean((Sw**2 - W2) / W2))
    return V0, np.std(vals)
sub1 = k1[::5]; sub3 = k3[::5]
G1, P1 = colsums(sub1); G3, P3 = colsums(sub3)
V1, e1 = V_boot(G1, P1); V3, e3 = V_boot(G3, P3)
print("direct V_1 = %.3f +- %.3f (claimed +0.337 +- 0.020); V_3 = %.3f +- %.3f (claimed -0.103 +- 0.013); n_k = %d, %d" % (V1, e1, V3, e3, len(sub1), len(sub3)))
# own_1 share of V_1 - V_3
print("own_1 / (V_1 - V_3) = %.2f (claimed 0.70)" % (own1_1 / (V1 - V3)))
# consistency: identity (p/k) = ((p-k)/k) on 2000 random pairs
bad = 0
for _ in range(2000):
    k = int(rng.choice(k1)); p = int(rng.choice(P_all))
    if gmpy2.jacobi(p, k) != gmpy2.jacobi((p - k) % k, k): bad += 1
print("identity (p/k)=((p-k)/k) mismatches:", bad)
