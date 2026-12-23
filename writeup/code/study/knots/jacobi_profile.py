"""Lane C, experiment 2.  Mean square of the quadratic-character sum over primes as a function of the conductor.
S_m = sum over the first N primes q = 1 mod 4 (q not dividing m) of the Jacobi symbol (q/m), for moduli m = p p'
(p, p' distinct primes 1 mod 4 drawn at random with ln m / ln P = u), u on a grid from 0.5 to 3.0, 400 moduli per u.
Reading: g(u) = mean S_m^2 / N.  Fair-sign value 1.
FROZEN before the run (from the Legendre-set measurement, where moduli and primes came from the same set):
  (a) g(u) = 1 within 2 se for u >= 2.2;  (b) g(u) < 0.9 for u in [1.0, 1.6];  (c) g rises monotonically on [1.5, 2].
Also: prime moduli m = p (Legendre, u <= 1) and the Chebyshev bias (mean S_m) per u.
"""
import sys, math, numpy as np, gmpy2
from sympy import primerange, isprime, nextprime
rng = np.random.default_rng(7)

def primes_1mod4(N):
    out = []
    for p in primerange(5, 10**9):
        if p % 4 == 1:
            out.append(p)
            if len(out) == N: break
    return np.array(out, dtype=np.int64)

def rand_prime_1mod4(lo, hi):
    while True:
        x = int(rng.integers(lo, hi)) | 1
        x = nextprime(x)
        if x % 4 == 1 and x < 2 * hi: return x

def S_of(m, Q):
    tot = 0
    for q in Q:
        if m % q: tot += int(gmpy2.jacobi(int(q), m))
    return tot

def main(N, nmod):
    Q = primes_1mod4(N); P = int(Q[-1]); lnP = math.log(P)
    Ql = [int(q) for q in Q]
    print('N = %d, P = %d, lnP = %.3f, moduli per u: %d' % (N, P, lnP, nmod))
    print('%5s %8s %8s %8s %8s %8s' % ('u', 'g=S2/N', 'se', 'meanS', 'se', 'kind'))
    rows = []
    for u in [0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.4, 2.6, 2.8, 3.0]:
        S = []
        for _ in range(nmod):
            if u <= 1.0:
                # prime modulus near P^u
                lo = P ** u * 0.8; p = rand_prime_1mod4(int(lo), int(lo * 1.25)); m = p
            else:
                # two primes, ln p + ln p' = u ln P, split at random fraction in [0.35, 0.65]
                f = rng.uniform(0.35, 0.65)
                a = P ** (u * f); b = P ** (u * (1 - f))
                p = rand_prime_1mod4(int(a * 0.9), int(a * 1.1)); pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
                while pp == p: pp = rand_prime_1mod4(int(b * 0.9), int(b * 1.1))
                m = p * pp
            S.append(S_of(m, Ql))
        S = np.array(S, dtype=float)
        g = np.mean(S**2) / N; se = np.std(S**2) / math.sqrt(nmod) / N
        print('%5.1f %8.4f %8.4f %8.2f %8.2f %8s' % (u, g, se, S.mean(), S.std() / math.sqrt(nmod), 'prime' if u <= 1 else 'pp'))
        rows.append((u, g, se, S.mean()))
    rows = np.array(rows)
    np.save('profile_%d.npy' % N, rows)
    ok = True
    hi = rows[rows[:, 0] >= 2.2]; r1 = rows[(rows[:, 0] >= 1.0) & (rows[:, 0] <= 1.6)]
    a = np.all(np.abs(hi[:, 1] - 1) < 2 * hi[:, 2]); b = np.all(r1[:, 1] < 0.9)
    mid = rows[(rows[:, 0] >= 1.5) & (rows[:, 0] <= 2.0)][:, 1]; c = np.all(np.diff(mid) > -0.01)
    for name, v in (('a: g=1 for u>=2.2', a), ('b: g<0.9 on [1,1.6]', b), ('c: rise on [1.5,2]', c)):
        print(('PASS ' if v else 'FAIL ') + name); ok &= v
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1200, int(sys.argv[2]) if len(sys.argv) > 2 else 200)
