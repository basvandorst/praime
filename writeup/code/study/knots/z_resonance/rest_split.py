# Exact split of the pair term per k by the size of the squarefree core |c| of nn' (n = p - k):
# contribution(|c| range) = sum_{pairs, |c| in range} w w' chi_k(p) chi_k(p').  Checks the 'c != +-1 averages to 0' step.
import math, sys, numpy as np
from sympy import primerange
xc = 27712.8; SIG = 0.1; x1, x2 = int(xc * math.exp(-3.5 * SIG)), int(xc * math.exp(3.5 * SIG)) + 1
def w(x): x = np.asarray(x, float); return np.exp(-0.5 * ((np.log(x) - math.log(xc)) / SIG) ** 2)
primes = np.array(list(primerange(x1, x2))); wp = w(primes); N = len(primes)
KMAX = int(9.0 * xc) + 1; LIM = KMAX + x2 + 10
core = np.arange(LIM, dtype=np.int64)
for q in range(2, int(math.isqrt(LIM)) + 1):
    q2 = q * q; idx = np.arange(q2, LIM, q2)
    while True:
        m = core[idx] % q2 == 0
        if not m.any(): break
        core[idx[m]] //= q2; idx = idx[m]
leg = {}
for p in primes:
    p = int(p); t = np.zeros(p, np.int8); t[(np.arange(1, p) ** 2) % p] = 1; t[t == 0] = -1; t[0] = 0; leg[p] = t
rng = np.random.default_rng(1)
edges_c = [1, 2, 10, 100, 1000, 10**4, 10**5, 10**6, 10**7, 10**9, 10**12]
bins = [(0.911, 1.174), (1.174, 1.515), (0.547, 0.706), (4.194, 5.409)]
kodd = np.arange(3, KMAX, 2); sf = np.ones(len(kodd), bool)
for d in range(3, int(math.isqrt(KMAX)) + 1, 2): sf[(d * d - 3) // 2::d * d] = False
kodd = kodd[sf]
for lo, hi in bins:
    ks = kodd[(kodd >= lo * xc) & (kodd < hi * xc)]; ks = rng.choice(ks, 40, replace=False)
    acc = np.zeros(len(edges_c) - 1); accR = np.zeros(len(edges_c) - 1); tot = 0.0; P = 0.0
    for k in ks:
        k = int(k); kst = k if k % 4 == 1 else -k
        chi = np.array([leg[int(p)][kst % int(p)] for p in primes], float)
        n = primes - k; ok = (n != 0) & (chi != 0)
        nn = n[ok]; ww = wp[ok]; ch = chi[ok]; cn = core[np.abs(nn)] * np.sign(nn)
        g = np.gcd.outer(np.abs(cn), np.abs(cn)); C = np.outer(cn, cn) // (g * g)  # signed core of nn'
        M = np.outer(ww * ch, ww * ch); np.fill_diagonal(M, 0.0); np.fill_diagonal(C, 0)
        absC = np.abs(C)
        for i in range(len(edges_c) - 1):
            sel = (absC >= edges_c[i]) & (absC < edges_c[i + 1])
            acc[i] += M[sel].sum() / (ww ** 2).sum()
        tot += M.sum() / (ww ** 2).sum(); P += 1
    print('bin [%.3f,%.3f) 40 k: total (A^2-P)/P = %+.4f' % (lo, hi, tot / P))
    for i in range(len(edges_c) - 1):
        print('   |c| in [%g,%g): %+.4f' % (edges_c[i], edges_c[i + 1], acc[i] / P))
