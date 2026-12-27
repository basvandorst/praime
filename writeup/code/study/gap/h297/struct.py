"""Descriptive structure, run BEFORE registration: contiguity, cycle geometry, sawtooth identity."""
import sys, math, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h280')
import passlib

# ---- (a) sawtooth multiplication theorem, exact rationals ----
def psi_exact(q):   # q Fraction -> psi(q) = {q} - 1/2 as exact Fraction
    return q - (q.numerator // q.denominator) - Fr(1, 2)
bad = 0; tot = 0
for k in range(1, 13):
    for cn in range(0, 17):
        c = Fr(cn, 17)
        for j in range(1, k + 1):
            if math.gcd(j, k) != 1: continue
            lhs = sum((psi_exact(c + Fr(m * j, k)) for m in range(k)), Fr(0))
            rhs = psi_exact(k * c)
            tot += 1
            if lhs != rhs: bad += 1
print("multiplication theorem sum_m psi(c+mj/k) = psi(kc): %d failures of %d" % (bad, tot))

# ---- (b) contiguity of passages in x, and cycle geometry ----
Y = 10**10
X = math.isqrt(Y)
gmin = Y / (2.0 * X)**3
W = int(1.145 * gmin**(-1/3)) + 2
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
x2 = xs * xs
beta = (Y % x2) / x2
gamma = Y / xs.astype(np.float64)**3
best = np.full(xs.shape, np.inf); kmin = np.ones(xs.shape, dtype=np.int64)
for k in range(1, W + 1):
    t = np.mod(k * beta, 1.0)
    v = (k * k) * gamma + np.minimum(t, 1.0 - t)
    u = v < best; best[u] = v[u]; kmin[u] = k
k = kmin
j = np.rint(k * beta).astype(np.int64) % k
n = np.rint(Y / x2.astype(np.float64) - j / k).astype(np.int64)
key = k * 10**12 + n * 10**6 + j
# a passage is contiguous iff key changes exactly once per passage along x
chg = np.r_[True, key[1:] != key[:-1]]
runs = int(chg.sum()); uniq = len(np.unique(key))
print("x-runs of constant key: %d ; distinct keys: %d ; contiguous: %s" % (runs, uniq, runs == uniq))
# run lengths vs k
rid = np.cumsum(chg) - 1
L = np.bincount(rid)
kr = k[chg]
print("passage length L: median %.1f  mean %.1f  max %d" % (np.median(L), L.mean(), L.max()))
print("k at passage:     median %.1f  mean %.1f  max %d" % (np.median(kr), kr.mean(), kr.max()))
print("L/k: median %.3f  mean %.3f  frac with L<k: %.3f" % (np.median(L/kr), (L/kr).mean(), (L < kr).mean()))
