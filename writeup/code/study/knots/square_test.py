"""Registered test of the F_q[t] law translated to Z.  F_q[t]: 1 - V'(n, 2n-1) = (I_n - 1)/(q^n - 1) exactly:
the deficit at a conductor just below the square of the prime range is (number of the other primes in the family)
divided by (number of nonzero residues).  Translation: primes q = 1 mod 4 up to P (N of them), conductor m with
ln m = u ln P, u just below 2:  FROZEN prediction  g(u) = 1 - N/P  (not 1 - 2N/P, not 1).
Fresh data: P = 2e5 (N ~ 8900), moduli m = p p' independent, 6000 per u, u = 1.8, 1.9, 1.95.
Decision per u: pass if |g - (1 - N/P)| < 2 se; the alternatives 1 and 1 - 2N/P are reported with their z.
"""
import sys, math, numpy as np, gmpy2
from sympy import nextprime
rng = np.random.default_rng(99)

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
    Q = primes_1mod4_upto(X); N = len(Q); P = int(Q[-1]); lnP = math.log(P); Ql = [int(q) for q in Q]
    pred = 1 - N / P
    print('N = %d, P = %d, lnP = %.3f, prediction 1 - N/P = %.4f, alternatives 1 and 1 - 2N/P = %.4f' % (N, P, lnP, pred, 1 - 2 * N / P), flush=True)
    allok = True
    for u in [1.8, 1.9, 1.95]:
        S = np.empty(nmod)
        for t in range(nmod):
            f = rng.uniform(0.35, 0.65); a = P ** (u * f); b = P ** (u * (1 - f))
            p = rand_prime_1mod4(int(a * 0.9), int(a * 1.1)); pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
            while pp == p: pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
            m = p * pp
            S[t] = sum(int(gmpy2.jacobi(q, m)) for q in Ql if m % q)
        g = np.mean(S**2) / N; se = np.std(S**2) / math.sqrt(nmod) / N
        ok = abs(g - pred) < 2 * se; allok &= ok
        print('u = %.2f  g = %.4f +- %.4f   z(1 - N/P) = %+.2f  z(1) = %+.2f  z(1 - 2N/P) = %+.2f  %s'
              % (u, g, se, (g - pred) / se, (g - 1) / se, (g - 1 + 2 * N / P) / se, 'PASS' if ok else 'FAIL'), flush=True)
    print('PASS' if allok else 'FAIL')

if __name__ == '__main__':
    main(int(float(sys.argv[1])) if len(sys.argv) > 1 else 200000, int(sys.argv[2]) if len(sys.argv) > 2 else 6000)
