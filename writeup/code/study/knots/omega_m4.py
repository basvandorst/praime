"""Loop 6: fourth spectral moment of the Jacobi graph by number of prime factors.
Sets of odd squarefree k = 1 mod 4 in (X/2, X] with omega(k) = w, for w = 1 (primes), 2, 3, 4; N elements each (same N, random sample when more exist).
L_ij = (k_i / k_j) Jacobi (symmetric for k = 1 mod 4).  m4 = Tr L^4 / N^3 (random-sign value 2 + O(1/N)); also m2 = Tr L^2 / N^2 (= 1 - 1/N exactly, check).
PREDICTION (written before the run): m4 decreases monotonically with w; m4(1) ~ 1.9, all-squarefree ~ 1.5 at this size, so m4(2) between them, m4(3), m4(4) lower.
Mechanism to test afterwards: row of k = ab is the Hadamard product of the rows of a and b when a, b are in the matrix's index set; here they are not
(all k have the same omega), so a decrease would come from the shared prime factors among the k's.  Control: random-sign matrices of size N.
X = 2e5, N = 1500 (primes 1 mod 4 in (1e5, 2e5]: ~ 4500, sampled).
"""
import sys, math, numpy as np, gmpy2
from sympy import factorint, primerange
rng = np.random.default_rng(23)
X = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
N = int(sys.argv[2]) if len(sys.argv) > 2 else 1500
lo = X // 2
pool = {1: [], 2: [], 3: [], 4: []}
# sieve omega and squarefreeness on (lo, X]
om = np.zeros(X + 1, dtype=np.int8); sqf = np.ones(X + 1, dtype=bool)
for p in primerange(2, X + 1):
    om[p::p] += 1
    sqf[p * p::p * p] = False
for k in range(lo + 1, X + 1, 4):            # k = 1 mod 4 if lo+1 = 1 mod 4; fix below
    pass
ks = np.arange(lo + 1, X + 1); ks = ks[(ks % 4 == 1) & sqf[ks]]
for w in pool:
    pool[w] = [int(k) for k in ks[om[ks] == w]]
print('X = %d: counts by omega (odd squarefree, 1 mod 4, in (X/2, X]):' % X, {w: len(v) for w, v in pool.items()}, flush=True)

def m4_of(vals):
    n = len(vals); L = np.zeros((n, n))
    for i in range(n):
        a = vals[i]
        for j in range(i + 1, n): L[i, j] = L[j, i] = int(gmpy2.jacobi(a, vals[j]))
    L2 = L @ L
    return float((L2 * L2).sum()) / n**3, float((L * L).sum()) / n**2

for w in sorted(pool):
    if len(pool[w]) < N: print('omega = %d: only %d elements, skipped' % (w, len(pool[w]))); continue
    vals = sorted(rng.choice(pool[w], N, replace=False).tolist())
    m4, m2 = m4_of(vals)
    print('omega = %d: N = %d  m4 = %.4f  m2 = %.4f' % (w, N, m4, m2), flush=True)
# control: random signs
R = rng.choice([-1.0, 1.0], size=(N, N)); R = np.triu(R, 1); R = R + R.T
R2 = R @ R; print('random signs: N = %d  m4 = %.4f' % (N, float((R2 * R2).sum()) / N**3), flush=True)

print('--- null with the same zero pattern: shuffle the signs of the nonzero entries (5 shuffles)')
for w in (1, 2, 3):
    vals = sorted(rng.choice(pool[w], N, replace=False).tolist())
    n = N; L = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n): L[i, j] = L[j, i] = int(gmpy2.jacobi(vals[i], vals[j]))
    L2 = L @ L; m4 = float((L2 * L2).sum()) / n**3; m2 = float((L * L).sum()) / n**2
    iu = np.triu_indices(n, 1); nz = L[iu] != 0
    sh = []
    for _ in range(5):
        S = np.zeros((n, n)); vals_s = L[iu].copy(); signs = rng.choice([-1.0, 1.0], size=int(nz.sum())); vals_s[nz] = signs
        S[iu] = vals_s; S = S + S.T; S2 = S @ S; sh.append(float((S2 * S2).sum()) / n**3)
    print('omega = %d: m4 = %.4f  m4/m2^2 = %.4f  | shuffled-sign null on same zero pattern: m4 = %.4f +- %.4f  (ratio %.4f)' % (w, m4, m4 / m2**2, np.mean(sh), np.std(sh), np.mean(sh) / m2**2), flush=True)
