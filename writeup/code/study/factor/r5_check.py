"""Independent: (1) sympy check of every r5 factorisation; (2) Lehman lemma restricted to b >= a
(coefficient a on the larger prime q) on random semiprimes with p >= sqrt(N/r)."""
import sys, random, math
from math import gcd, isqrt
import sympy
n = bad = 0
for line in open('r5.txt'):
    if line.startswith('#CASE'):
        t = line.split(); N, p = int(t[1]), int(t[2]); q = N // p; n += 1
        bad += not (p * q == N and sympy.isprime(p) and sympy.isprime(q))
print(f'r5 factorisations: {n}, bad {bad}')
rng = random.Random(123); T = fails = 0; worst_ratio = 0
for _ in range(3000):
    D = rng.choice([12, 16, 20, 24]); N0 = 10 ** D
    e = rng.uniform(0.4, 0.5)
    p = sympy.randprime(int(N0 ** e / 3), int(N0 ** e)); q = sympy.randprime(N0 // p // 3 + 1, N0 // p)
    if p > q: p, q = q, p
    if p == q: continue
    N = p * q; r = max(1, round(0.25 * N ** 0.2))
    if p * p * r < N: continue
    T += 1; ok = False; sq = math.isqrt(N)
    for a in range(1, isqrt(r) + 2):
        for b in range(a, r // a + 1):
            if gcd(a, b) != 1: continue
            x = a * q + b * p; x0 = isqrt(4 * a * b * N); x0 += x0 * x0 < 4 * a * b * N
            if 0 <= x - x0 < int(sq / (4 * r * math.sqrt(a * b))) + 1:
                ok = True; break
        if ok: break
    fails += not ok
print(f'Lehman lemma with b >= a: {T} semiprimes, failures {fails}')
