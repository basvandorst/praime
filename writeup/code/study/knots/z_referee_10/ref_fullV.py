import math, numpy as np, gmpy2
from sympy import primerange
x1, x2 = 450000, 600000; xc = math.sqrt(x1*x2)
P = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(P)
klo, khi = int(0.9*xc), int(1.1*xc)
sieve = np.ones(khi+1, dtype=bool)
for q in primerange(2, math.isqrt(khi)+1): sieve[q*q::q*q] = False
ks = np.array([k for k in range(klo|1, khi+1, 2) if sieve[k]], dtype=np.int64)
plist = P.tolist(); grp = np.arange(N) % 16
rng = np.random.default_rng(3)
for c in (1, 3):
    kk = ks[ks % 4 == c]
    G = np.zeros((len(kk), 16)); Pg = np.zeros((len(kk), 16))
    for i, k in enumerate(kk.tolist()):
        for j, p in enumerate(plist):
            if p != k:
                G[i, grp[j]] += gmpy2.jacobi(p, k); Pg[i, grp[j]] += 1
    S = G.sum(1); PP = Pg.sum(1); per = (S**2 - PP)/PP
    V0 = per.mean(); kse = per.std()/math.sqrt(len(kk))
    vals = []
    for b in range(200):
        w = np.bincount(rng.integers(0, 16, 16), minlength=16).astype(float)
        Sw = G @ w; W2 = Pg @ (w**2); vals.append(np.mean((Sw**2 - W2)/W2))
    print("class %d: V = %.4f, prime-bootstrap s.e. %.4f, k-scatter s.e. %.4f, n_k %d" % (c, V0, np.std(vals), kse, len(kk)))
    if c == 1:
        for lo, hi in ((0.9, 0.95), (0.95, 1.0), (1.0, 1.05), (1.05, 1.1)):
            m = (kk >= lo*xc) & (kk < hi*xc); print("   sub-band [%.2f,%.2f): V_1 = %.3f (n_k %d)" % (lo, hi, per[m].mean(), m.sum()))
