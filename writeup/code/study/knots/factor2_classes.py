# Exact split of the dual sum (prefactor X/sqrt D, verified) into classes: A: l = j^2 in bracket 1; B: l = j^2 in bracket 2 (the -(1/2) chi_D(2) sum);
# C: l = 2 j^2 in either bracket; D: all other l.  Units W^2/N, primes 1 mod 4 <= P0, u in argv.  Compare with the coded kernel (predict).
import math, sys, numpy as np
from sympy import mobius
def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
def kron(d, l):
    r = 1
    while l % 2 == 0:
        l //= 2
        if d % 2 == 0: return 0
        r *= 1 if d % 8 in (1, 7) else -1
    return r * jacobi(d, l)
def phihat(y):
    z = 2 * math.pi * y; return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z**4 - 6 * z**2 + 3)
F0 = 3 * math.sqrt(2 * math.pi)
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
Q = [p for p in range(5, P0 + 1) if p % 4 == 1 and all(p % d for d in range(2, int(p**0.5) + 1))]
N = len(Q); P = Q[-1]
W2 = sum(q**-0.5 for q in Q)**2 - sum(1 / q for q in Q)
for u in us:
    M = P ** u; KMAX = int(7.5 * M); Den = N * 4 / math.pi**2 * M * F0 / 2
    cls = np.zeros(4)
    for p in Q:
        for q in Q:
            if p == q: continue
            D = p * q; c2 = kron(D, 2)
            for a in range(1, int(math.sqrt(KMAX)) + 2, 2):
                mu = int(mobius(a))
                if mu == 0 or math.gcd(a, D) > 1: continue
                X = M / a / a; pref = mu * X / math.sqrt(D)
                ells = np.arange(1, int(1.5 * D / X) + 60); chi = np.array([kron(D, int(l)) for l in ells])
                issq = np.array([math.isqrt(int(l))**2 == l for l in ells]); is2sq = np.array([(l % 2 == 0) and math.isqrt(int(l // 2))**2 == l // 2 for l in ells])
                t1 = pref * chi * phihat(ells * X / D); t2 = -0.5 * c2 * pref * chi * phihat(ells * X / (2 * D))
                cls[0] += t1[issq].sum(); cls[1] += t2[issq].sum(); cls[2] += t1[is2sq].sum() + t2[is2sq].sum()
                cls[3] += t1[~issq & ~is2sq].sum() + t2[~issq & ~is2sq].sum()
    cls /= Den * (W2 / N)
    print('P = %d (N = %d), u = %.1f: A (j^2, bracket 1) = %+.4f; B (j^2, bracket 2) = %+.4f; C (2j^2) = %+.4f; D (rest) = %+.4f; total = %+.4f  [units W^2/N; coded kernel = A/2 + B/2 if the factor-2 reading is right]' % (P, N, u, *cls, cls.sum()), flush=True)
