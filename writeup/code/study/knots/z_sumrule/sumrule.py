# Z analogue of the F_q[t] self-dual sum rule: T(lambda) = mean over ordered pairs of distinct primes p, p' = 1 mod 4 in [x, 2x]
# of C(lambda) = sum_{k odd squarefree <= lambda sqrt(p p')} (k/p)(k/p').  Grid lambda = 0.05..4 step 0.05 (stored at step 0.1 for the bootstrap).
import sys, time, numpy as np
from sympy import primerange
x = int(sys.argv[1]); maxpairs = int(sys.argv[2]) if len(sys.argv) > 2 else 0; seed = 1
t0 = time.time()
P = np.array([p for p in primerange(x, 2 * x) if p % 4 == 1]); nP = len(P)
Kmax = int(4 * 2 * x) + 1
sf = np.ones(Kmax + 1, dtype=bool); sf[0] = False
for a in range(2, int(Kmax ** 0.5) + 1): sf[a * a::a * a] = False
K = np.nonzero(sf)[0]; K = K[K % 2 == 1]; nK = len(K)
# Legendre tables
L = np.zeros((nP, nK), dtype=np.int8)
for i, p in enumerate(P):
    res = np.zeros(p, dtype=np.int8); res[(np.arange(1, p) ** 2) % p] = 1; tab = np.where(np.arange(p) == 0, 0, 2 * res - 1).astype(np.int8)
    L[i] = tab[K % p]
lam = np.arange(1, 81) * 0.05
rng = np.random.default_rng(seed)
if maxpairs and nP * (nP - 1) > maxpairs:
    I = rng.integers(0, nP, maxpairs); J = rng.integers(0, nP, maxpairs); m = I != J; I, J = I[m], J[m]; sub = True
else:
    I, J = np.nonzero(~np.eye(nP, dtype=bool)); sub = False
npairs = len(I)
S = np.zeros((npairs, len(lam)), dtype=np.int32)
CH = max(1, 200000000 // (nK * 4))
for s in range(0, npairs, CH):
    ii, jj = I[s:s + CH], J[s:s + CH]
    prod = (L[ii].astype(np.int16) * L[jj]).astype(np.int8); cs = np.cumsum(prod, axis=1, dtype=np.int32)
    thr = lam[None, :] * np.sqrt(P[ii].astype(float) * P[jj])[:, None]   # (chunk, nlam)
    idx = np.searchsorted(K, thr, side='right') - 1                          # index of last k <= thr
    S[s:s + CH] = np.where(idx >= 0, np.take_along_axis(cs, np.maximum(idx, 0), axis=1), 0)
T = S.mean(0); se_pairs = S.std(0, ddof=1) / np.sqrt(npairs)
# block bootstrap over primes: resample primes, average over available pairs with both endpoints in the sample (multiplicity-weighted)
B = 200; Tb = np.zeros((B, len(lam)))
# per-prime-pair matrix of S for the full set (only when not subsampled); for subsampled, bootstrap by weighting pairs
Pw = np.zeros(nP)
for b in range(B):
    cnt = np.bincount(rng.integers(0, nP, nP), minlength=nP).astype(float)
    w = cnt[I] * cnt[J]; Tb[b] = (w[:, None] * S).sum(0) / w.sum()
se_boot = Tb.std(0, ddof=1)
# zero crossing
def crossing(T):
    for a in range(len(lam) - 1):
        if T[a] > 0 >= T[a + 1]: return lam[a] + (lam[a + 1] - lam[a]) * T[a] / (T[a] - T[a + 1])
    return float('nan')
lam0 = crossing(T); lam0_b = np.array([crossing(t) for t in Tb]); lam0_b = lam0_b[~np.isnan(lam0_b)]
print('x = %d: %d primes = 1 mod 4 in [x, 2x], %d odd squarefree k <= %d, %d ordered pairs%s, %.0f s' % (x, nP, nK, Kmax, npairs, ' (random subsample)' if sub else '', time.time() - t0))
print('lambda_0 (zero crossing) = %.3f, bootstrap over primes: %.3f +- %.3f (%d/%d resamples crossed)' % (lam0, lam0_b.mean(), lam0_b.std(ddof=1), len(lam0_b), B))
i1 = np.argmin(abs(lam - 1.0)); i3 = np.argmin(abs(lam - 1 / 3))
print('T(1) = %.4f +- %.4f (boot), T(0.35) = %.4f +- %.4f, T(0.05) = %.4f' % (T[i1], se_boot[i1], T[i3], se_boot[i3], T[0]))
print(' lambda      T    se_pairs  se_boot')
for a in range(len(lam)):
    if a % 2 == 1 or a < 6: print(' %5.2f  %8.4f  %8.4f  %8.4f' % (lam[a], T[a], se_pairs[a], se_boot[a]))
np.savez('sumrule_x%d.npz' % x, lam=lam, T=T, se_pairs=se_pairs, se_boot=se_boot, Tb=Tb, P=P)
