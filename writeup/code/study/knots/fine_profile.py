"""Fine Z profile g(u) for u = 1.0 .. 3.0 step 0.1, P = 2e5 (primes 1 mod 4), conductors m = p1 p2 (p1, p2 = 1 mod 4 primes,
split f uniform in [0.35, 0.65]), 3000 independent moduli per u.  Output: u, g, se, and the implied Phi_eff = (1 - g) N / (sum p^-1/2)^2.
No hypothesis is tested here; this is the target curve for the Z twin derivation.  Seed 2024."""
import sys, math, numpy as np, gmpy2
from sympy import nextprime
rng = np.random.default_rng(2024)

def primes_1mod4_upto(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X**0.5) + 1):
        if s[i]: s[i*i::i] = False
    p = np.nonzero(s)[0]; return p[(p % 4 == 1) & (p >= 5)]

def rand_prime_1mod4(lo, hi):
    while True:
        x = nextprime(int(rng.integers(lo, hi)) | 1)
        if x % 4 == 1: return x

def main(X, nmod):
    Q = primes_1mod4_upto(X); N = len(Q); P = int(Q[-1]); Ql = [int(q) for q in Q]
    W2 = float((Q.astype(float) ** -0.5).sum()) ** 2
    print('N = %d, P = %d, lnP = %.3f, (sum p^-1/2)^2/N = %.4f' % (N, P, math.log(P), W2 / N), flush=True)
    print('%5s %8s %8s %8s %8s' % ('u', 'g', 'se', 'Phi_eff', 'se_Phi'), flush=True)
    for u in np.arange(1.0, 3.01, 0.1):
        S = np.empty(nmod)
        for t in range(nmod):
            f = rng.uniform(0.35, 0.65); a = P ** (u * f); b = P ** (u * (1 - f))
            p = rand_prime_1mod4(max(5, int(a * 0.9)), int(a * 1.1) + 20); pp = rand_prime_1mod4(max(5, int(b * 0.9)), int(b * 1.1) + 20)
            while pp == p: pp = rand_prime_1mod4(max(5, int(b * 0.9)), int(b * 1.1) + 20)
            m = p * pp
            S[t] = sum(int(gmpy2.jacobi(q, m)) for q in Ql if m % q)
        g = np.mean(S**2) / N; se = np.std(S**2) / math.sqrt(nmod) / N
        print('%5.2f %8.4f %8.4f %8.3f %8.3f' % (u, g, se, (1 - g) * N / W2, se * N / W2), flush=True)

if __name__ == '__main__':
    main(200000, 3000)
