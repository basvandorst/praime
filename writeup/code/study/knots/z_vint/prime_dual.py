# Does the dual-square series work with the PRIME weight?  S_k = sum_p chi_k(p) = (2/sqrt k) sum_{m>=1} chi_k(m) X_k(m),
# X_k(m) = Re/Im W_k(m), W_k(m) = sum_p e(m p / k) (exponential sum over the cell's primes p = 1 mod 4).
# Exact per k:  sum_{m=1}^{(k-1)/2} (4/k) X(m)^2 = P + chi(-1) C_k - 2 P^2/k [even]   (C_k = #{p + p' = 2k}),
# so  E[S^2] = P + chi(-1) C - 2P^2/k [even] - gcd-deficit + offdiag,   offdiag = (4/k) sum_{m != m', m m' = square} E[chi(m m')] X X'.
# We test the truncated square-pair offdiag with rho against the direct V.  argv: x1 x2 nk M
import numpy as np, math, sys, time
from sympy import primerange, factorint
from common import *
x1, x2, nk, M = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
xc, js = cell(x1, x2)
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
pset = set(primes.tolist())
spf = spf_sieve(int(1.1 * xc) + 2)
g = np.ones(M + 1)
for q in primerange(3, M + 1): g[q::q] *= q / (q + 1)
sqf = [d for d in range(1, M + 1) if all(v == 1 for v in factorint(d).values())]
NN, NP, RHO = [], [], []
for d in sqf:
    a = np.arange(1, math.isqrt(M // d) + 1); n = d * a * a
    n1, n2 = np.meshgrid(n, n, indexing="ij"); n1 = n1.ravel(); n2 = n2.ravel(); off = n1 != n2
    n1, n2 = n1[off], n2[off]
    NN.append(n1); NP.append(n2); RHO.append(g[n1] * g[n2] / g[np.gcd(n1, n2)])
NN = np.concatenate(NN); NP = np.concatenate(NP); RHO = np.concatenate(RHO); MX = np.maximum(NN, NP)
cuts = [c for c in (30, 100, 300, 1000, 3000, 10000) if c <= M]
rng = np.random.default_rng(7)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf)
m_all = np.arange(1, M + 1, dtype=np.int64)
t0 = time.time()
for cls in (1, 3):
    kk = np.sort(rng.choice(ks[ks % 4 == cls], nk, replace=False))
    rows = []
    for k in kk:
        k = int(k)
        col = jacobi_col(k, primes, spf).astype(np.int64); S = col.sum()
        C = sum(1 for p in primes if (2 * k - p) in pset)
        # W(m) in chunks
        X = np.zeros(M)
        for s in range(0, M, 500):
            mm = m_all[s:s + 500]
            W = np.exp(2j * np.pi * np.outer(mm, primes) / k).sum(axis=1)
            X[s:s + 500] = W.real if cls == 1 else W.imag
        prod = RHO * X[NN - 1] * X[NP - 1]
        off = [(4.0 / k) * prod[MX <= c].sum() for c in cuts]
        base = P + (C if cls == 1 else -C) - (2 * P * P / k if cls == 1 else 0.0)
        rows.append([S * S - P, base - P] + off)
    rows = np.array(rows); mean = rows.mean(axis=0) / P; se = rows.std(axis=0) / math.sqrt(nk) / P
    print(f"class {cls}: {nk} k; direct V = {mean[0]:+.4f} ± {se[0]:.4f};  (chi(-1) C - 2P^2/k)/P = {mean[1]:+.4f} ± {se[1]:.4f}")
    print("   offdiag square pairs / P by cutoff " + ", ".join(f"M<={c}: {mean[2+i]:+.4f}±{se[2+i]:.4f}" for i, c in enumerate(cuts)))
    print("   => predicted V (base + offdiag) by cutoff: " + ", ".join(f"{mean[1]+mean[2+i]:+.4f}" for i in range(len(cuts))), f"  t={time.time()-t0:.0f}s", flush=True)
