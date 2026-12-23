"""Lane C, experiment 2b: the conductor profile with independent moduli at higher precision (2000 moduli per u).
FROZEN before the run: g(u) = 1 within 0.03 for u = 2.4, 3.0; g(1.3), g(1.6) < 0.9; g(1.9) in [0.88, 0.99].
Moduli m = p p', p, p' random primes 1 mod 4 with ln p + ln p' = u ln P (random split 0.35..0.65).
"""
import sys, math, numpy as np, gmpy2
from sympy import primerange, nextprime
rng = np.random.default_rng(11)

def primes_1mod4(N):
    out = []
    for p in primerange(5, 10**9):
        if p % 4 == 1:
            out.append(p)
            if len(out) == N: break
    return np.array(out, dtype=np.int64)

def rand_prime_1mod4(lo, hi):
    while True:
        x = nextprime(int(rng.integers(lo, hi)) | 1)
        if x % 4 == 1: return x

def main(N, nmod):
    Q = primes_1mod4(N); P = int(Q[-1]); lnP = math.log(P); Ql = [int(q) for q in Q]
    print('N = %d, P = %d, lnP = %.3f, moduli per u: %d' % (N, P, lnP, nmod))
    res = {}
    for u in [1.3, 1.6, 1.9, 2.2, 2.4, 3.0]:
        S = np.empty(nmod)
        for t in range(nmod):
            f = rng.uniform(0.35, 0.65); a = P ** (u * f); b = P ** (u * (1 - f))
            p = rand_prime_1mod4(int(a * 0.9), int(a * 1.1)); pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
            while pp == p: pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
            m = p * pp
            S[t] = sum(int(gmpy2.jacobi(q, m)) for q in Ql if m % q)
        g = np.mean(S**2) / N; se = np.std(S**2) / math.sqrt(nmod) / N
        res[u] = (g, se)
        print('u = %.1f  g = %.4f +- %.4f   mean S = %.2f +- %.2f' % (u, g, se, S.mean(), S.std() / math.sqrt(nmod)), flush=True)
    checks = [('g(2.4) = 1 +- 0.03', abs(res[2.4][0] - 1) < 0.03), ('g(3.0) = 1 +- 0.03', abs(res[3.0][0] - 1) < 0.03),
              ('g(1.3) < 0.9', res[1.3][0] < 0.9), ('g(1.6) < 0.9', res[1.6][0] < 0.9),
              ('g(1.9) in [0.88, 0.99]', 0.88 <= res[1.9][0] <= 0.99)]
    ok = True
    for name, v in checks: print(('PASS ' if v else 'FAIL ') + name); ok &= v
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2400, int(sys.argv[2]) if len(sys.argv) > 2 else 2000)
