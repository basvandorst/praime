# Exact check: S_k = (2/sqrt k) sum_{m=1}^{(k-1)/2} chi_k(m) Re sum_p e(m p / k) for k = 1 mod 4 squarefree.
import numpy as np, sys, math
from sympy import primerange, factorint
x1, x2 = int(sys.argv[1]), int(sys.argv[2])
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64)
xc = (x1 * x2) ** 0.5
d = np.load(sys.argv[3]); ks = d["ks"]; S = d["S"]
rng = np.random.default_rng(1)
for j in rng.choice(len(ks), 4, replace=False):
    k = int(ks[j]); half = (k - 1) // 2
    chi = np.ones(half + 1, dtype=np.int8)
    for q in factorint(k):
        tab = np.full(q, -1, dtype=np.int8); tab[(np.arange(1, q) ** 2) % q] = 1; tab[0] = 0
        chi *= tab[np.arange(half + 1) % q]
    tot = 0.0; parts = []
    for m0 in range(1, half + 1, 3000):
        ms = np.arange(m0, min(half + 1, m0 + 3000))
        Xm = np.exp(2j * np.pi * np.outer(ms, primes) / k).sum(axis=1).real
        tot += float((chi[ms] * Xm).sum())
        if m0 == 1: parts = [(int(m), int(chi[m]), float(Xm[i])) for i, m in enumerate(ms[:8])]
    print(f"k={k} S={S[j]} gauss={2 * tot / math.sqrt(k):.6f}  first terms (m, chi, X): {parts[:6]}")
