# Exact column moments restricted to squarefree shift cores c <= C, per class (k mod 8, p mod 8), peak band r in [0.9, 1.1].
# argv: x1 x2 tag.  Writes exact_{tag}.json and prints the convergence table V_C, R4_C (C = 1..210, all).
# Normalisation by the FULL class count P (as own_c in 10c): V_C = E[(S_C^2 - P_C)/P], R4_C = E[D4_C/P^2] - 3 V_C^2 (referee's D4 over distinct primes).
import numpy as np, sys, time, json
from sympy import primerange
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
t0 = time.time()
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(primes)
pcls = (primes % 8 == 5).astype(int)        # 0: p = 1 mod 8, 1: p = 5 mod 8
G = 16; rng = np.random.default_rng(5); grp = rng.integers(0, G, N)
kmin, kmax = int(0.9 * xc), int(1.1 * xc) + 1
sq = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(kmin, kmax + 1, dtype=np.int64); ks = ks[(ks % 2 == 1) & sq[ks]]; K = len(ks)
print(tag, "N", N, "N1", int((pcls == 0).sum()), "K", K, flush=True)
L = np.zeros((N, K), dtype=np.int8)
for i, p in enumerate(primes):
    p = int(p); tab = np.full(p, -1, dtype=np.int8); tab[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1; tab[0] = 0
    L[i] = tab[ks % p]
print("L done", round(time.time() - t0), flush=True)
nmax = max(x2 - kmin, kmax - x1) + 2
core = np.arange(nmax + 1, dtype=np.int64)
for q in range(2, int(nmax ** 0.5) + 1):
    q2 = q * q
    while True:
        m = core % q2 == 0; m[0] = False
        if not m.any(): break
        core[m] //= q2
CB = [1, 2, 3, 5, 10, 20, 30, 50, 70, 100, 150, 210]          # cumulative core bins; last bin = cores > 210 (rough)
NB = len(CB) + 1
cmap = np.full(nmax + 1, NB - 1, dtype=np.int8)
cv = core.copy()
for b in range(NB - 2, -1, -1): cmap[cv <= CB[b]] = b
cmap[0] = NB - 1
Bg = np.zeros((NB, 2, G, K), dtype=np.int16); ng = np.zeros((NB, 2, G, K), dtype=np.int16)
ar = np.arange(K)
for i, p in enumerate(primes):
    ci = cmap[np.abs(int(p) - ks)]
    np.add.at(Bg[:, pcls[i], grp[i], :], (ci, ar), L[i]); np.add.at(ng[:, pcls[i], grp[i], :], (ci, ar), (L[i] != 0).astype(np.int16))
print("sums done", round(time.time() - t0), flush=True)
del L
Bc = np.cumsum(Bg, axis=0).astype(np.float64); nc = np.cumsum(ng, axis=0).astype(np.float64)   # cumulative over bins: cores <= CB[b]; last = all
def stats(S, P, Pf):
    # S, P: (G, K') group sums; weighted identities; returns (V, R4) and bootstrap se, plus a k-split se of R4
    def one(w, kmask=None):
        Sw = (w[:, None] * S).sum(0); W2 = (w[:, None] ** 2 * P).sum(0); W4 = (w[:, None] ** 4 * P).sum(0); S3 = (w[:, None] ** 3 * S).sum(0); Wf = (w[:, None] ** 2 * Pf).sum(0)
        if kmask is not None: Sw, W2, W4, S3, Wf = Sw[kmask], W2[kmask], W4[kmask], S3[kmask], Wf[kmask]
        D4 = Sw ** 4 - W4 - 3 * (W2 ** 2 - W4) - 6 * (W2 * Sw ** 2 - 2 * Sw * S3 + 2 * W4 - W2 ** 2)
        V = np.mean((Sw ** 2 - W2) / Wf); D = np.mean(D4 / Wf ** 2)
        return np.array([V, D - 3 * V * V, np.mean(W2)])
    m = one(np.ones(G))
    B = np.array([one(np.bincount(rng.integers(0, G, G), minlength=G).astype(float)) for _ in range(200)])
    Kp = S.shape[1]; part = rng.integers(0, 8, Kp)
    J = np.array([one(np.ones(G), part == j) for j in range(8)])
    return m, B.std(0), J.std(0) / np.sqrt(8)
res = {}
labels = ["C<=%d" % c for c in CB] + ["all"]
for kname, kmask in [("k1mod8", ks % 8 == 1), ("k5mod8", ks % 8 == 5), ("k3mod8", ks % 8 == 3), ("k7mod8", ks % 8 == 7), ("k1mod4", ks % 4 == 1), ("k3mod4", ks % 4 == 3)]:
    ksel = np.where(kmask)[0]
    for pname, pidx in [("p1", [0]), ("p5", [1]), ("all", [0, 1])]:
        print("== %s %s (n_k = %d)" % (kname, pname, len(ksel)), flush=True)
        print("  %-8s %8s %8s | %8s %8s %8s | %8s" % ("cores", "V", "se", "R4", "se_p", "se_k", "P"))
        for b in range(NB):
            S = Bc[b][pidx][:, :, ksel].sum(0); P = nc[b][pidx][:, :, ksel].sum(0); Pf = nc[NB - 1][pidx][:, :, ksel].sum(0)
            m, s, j = stats(S, P, Pf)
            res["%s_%s_%s" % (kname, pname, labels[b])] = [float(m[0]), float(s[0]), float(m[1]), float(s[1]), float(j[1]), float(m[2])]
            print("  %-8s %+8.4f %8.4f | %+8.4f %8.4f %8.4f | %8.1f" % (labels[b], m[0], s[0], m[1], s[1], j[1], m[2]), flush=True)
json.dump(res, open("exact_%s.json" % tag, "w"))
print("done", round(time.time() - t0))
