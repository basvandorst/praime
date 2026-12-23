"""Lane C, experiment 4: scaling of the deficit with P.  Primes q = 1 mod 4 up to P ~ 1.2e6 (N ~ 46000);
moduli m = p p' independent, u = 1.3 and 1.6 (2000 each, split 0.35..0.65).
FROZEN before the run (from P = 46829, lnP = 10.754: g(1.3) = 0.751 +- 0.023, g(1.6) = 0.836 +- 0.026):
  H1 (deficit = c(u)/lnP, c fixed): g(1.3) = 1 - 0.249*10.754/lnP,  g(1.6) = 1 - 0.164*10.754/lnP
  H2 (deficit independent of P):     g(1.3) = 0.751,                g(1.6) = 0.836
Decision: the hypothesis with the smaller |z| at both u, if the other is excluded at > 2.5 se on the pooled reading.
"""
import sys, math, numpy as np, gmpy2
from sympy import nextprime
rng = np.random.default_rng(31)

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
    Q = primes_1mod4_upto(X); N = len(Q); P = int(Q[-1]); lnP = math.log(P)
    Ql = [int(q) for q in Q]
    print('N = %d, P = %d, lnP = %.3f, moduli per u: %d' % (N, P, lnP, nmod), flush=True)
    res = {}
    for u in [1.3, 1.6]:
        S = np.empty(nmod)
        for t in range(nmod):
            f = rng.uniform(0.35, 0.65); a = P ** (u * f); b = P ** (u * (1 - f))
            p = rand_prime_1mod4(int(a * 0.9), int(a * 1.1)); pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
            while pp == p: pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
            m = p * pp
            S[t] = sum(int(gmpy2.jacobi(q, m)) for q in Ql if m % q)
        g = np.mean(S**2) / N; se = np.std(S**2) / math.sqrt(nmod) / N
        res[u] = (g, se)
        print('u = %.1f  g = %.4f +- %.4f   mean S = %.1f +- %.1f' % (u, g, se, S.mean(), S.std() / math.sqrt(nmod)), flush=True)
    h1 = {1.3: 1 - 0.249 * 10.754 / lnP, 1.6: 1 - 0.164 * 10.754 / lnP}; h2 = {1.3: 0.751, 1.6: 0.836}
    z1 = sum(((res[u][0] - h1[u]) / res[u][1])**2 for u in res); z2 = sum(((res[u][0] - h2[u]) / res[u][1])**2 for u in res)
    print('H1 (1/lnP): predictions %.4f, %.4f  chi2 = %.2f' % (h1[1.3], h1[1.6], z1))
    print('H2 (const): predictions %.4f, %.4f  chi2 = %.2f' % (h2[1.3], h2[1.6], z2))
    print('decision:', 'H1' if z1 < z2 and z2 > 6.25 else 'H2' if z2 < z1 and z1 > 6.25 else 'undecided')

if __name__ == '__main__':
    main(int(float(sys.argv[1])) if len(sys.argv) > 1 else 1200000, int(sys.argv[2]) if len(sys.argv) > 2 else 2000)
