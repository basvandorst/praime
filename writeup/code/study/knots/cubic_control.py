"""Lane C, experiment 5: unitary control.  Same primes q (first N primes 1 mod 4, up to P), but the character is a
CUBIC character mod a prime modulus p = 1 mod 3 near P^u: chi(q) = omega^k where q^((p-1)/3) = g^(k (p-1)/3) mod p,
realised as: r = pow(q, (p-1)//3, p) in {1, w, w^2} (the cube roots of unity mod p); map to the complex cube roots.
S_p = sum_q chi(q);  g(u) = <|S_p|^2>/N.  Fair value 1.  The family of cubic characters is unitary (Katz-Sarnak),
while the quadratic family is symplectic.
FROZEN: if the quadratic deficit (g about 0.80-0.84 at u = 1.3-1.6 for prime moduli) is a symplectic-family effect,
the cubic family gives g(u) = 1 within 2 se at u = 1.3, 1.6, 2.0 (except for the O(1/lnP) terms common to any family,
which we cannot pin here: take |g - 1| < 0.08 as the pass condition and report the value).
"""
import sys, math, cmath, numpy as np
from sympy import primerange, nextprime
rng = np.random.default_rng(5)

def primes_1mod4(N):
    out = []
    for p in primerange(5, 10**9):
        if p % 4 == 1:
            out.append(p)
            if len(out) == N: break
    return [int(p) for p in out]

def rand_prime_1mod3(lo, hi):
    while True:
        x = nextprime(int(rng.integers(lo, hi)) | 1)
        if x % 3 == 1: return int(x)

def main(N, nmod):
    Q = primes_1mod4(N); P = Q[-1]; lnP = math.log(P)
    print('N = %d, P = %d, lnP = %.3f, cubic characters, %d prime moduli per u' % (N, P, lnP, nmod))
    w = cmath.exp(2j * math.pi / 3)
    res = {}
    for u in [1.3, 1.6, 2.0]:
        lo = P ** u
        vals = []
        for _ in range(nmod):
            p = rand_prime_1mod3(int(lo * 0.9), int(lo * 1.1))
            e = (p - 1) // 3
            # a primitive cube root of unity mod p
            g = 2
            while pow(g, e, p) == 1: g += 1
            w1 = pow(g, e, p); w2 = (w1 * w1) % p
            tab = {1: 1, w1: w, w2: w * w}
            S = 0
            for q in Q:
                if q != p: S += tab[pow(q, e, p)]
            vals.append(abs(S) ** 2)
        vals = np.array(vals)
        res[u] = (vals.mean() / N, vals.std() / math.sqrt(nmod) / N)
        print('  u = %.1f  g = %.4f +- %.4f' % (u, *res[u]), flush=True)
    ok = all(abs(res[u][0] - 1) < 0.08 for u in res)
    print(('PASS' if ok else 'FAIL') + ' cubic (unitary) family: |g - 1| < 0.08 at u = 1.3, 1.6, 2.0')

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2400, int(sys.argv[2]) if len(sys.argv) > 2 else 600)
