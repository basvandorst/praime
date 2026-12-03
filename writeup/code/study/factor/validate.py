"""Independent check: every #CASE line (N, p) -> sympy primality of p and N/p, p*q == N.
Plus the Lehman lemma as implemented (windows of harvey.py), using true p, q."""
import sys, random, math
from math import gcd, isqrt
import sympy
bad = 0; n = 0
for line in open(sys.argv[1]):
    if line.startswith('#CASE'):
        _, N, p = line.split(); N, p = int(N), int(p)
        q = N // p
        n += 1
        if not (p * q == N and sympy.isprime(p) and sympy.isprime(q) and 1 < p < N):
            bad += 1; print('BAD', N, p)
print(f'factorisations checked: {n}, bad: {bad}')

rng = random.Random(99)
fails = 0; T = 0; worst = 0
for _ in range(3000):
    D = rng.choice([12, 16, 20, 24])
    N0 = 10 ** D
    r = max(1, round(0.25 * N0 ** 0.2))
    e = rng.uniform(0.4, 0.5)          # p from N^0.4 to N^0.5
    p = sympy.randprime(int(N0 ** e / 3), int(N0 ** e))
    q = sympy.randprime(N0 // p // 3 + 1, N0 // p)
    if p > q: p, q = q, p
    N = p * q
    r = max(1, round(0.25 * N ** 0.2))
    if p * p * r < N:                  # outside Lehman range: Strassen's job
        continue
    T += 1
    sq = math.isqrt(N); ok = False
    for a in range(1, r + 1):
        for b in range(1, r // a + 1):
            if gcd(a, b) != 1: continue
            x = a * q + b * p
            x0 = isqrt(4 * a * b * N); x0 += x0 * x0 < 4 * a * b * N
            w = int(sq / (4 * r * math.sqrt(a * b))) + 1
            if 0 <= x - x0 < w:
                ok = True; break
        if ok: break
    fails += not ok
print(f'Lehman lemma (as implemented): {T} semiprimes with p >= sqrt(N/r), failures {fails}')
