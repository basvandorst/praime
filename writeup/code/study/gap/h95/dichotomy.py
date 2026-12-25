"""Referee check of h92 Lemma 1 (N^2 = -1 mod n, N = standard glue) and Lemma 2 (exact dichotomy)
on random primitive directions, exact arithmetic (mpmath 60 digits)."""
import json, random
from math import gcd, isqrt
import mpmath as mp
mp.mp.dps = 60

def ext_gcd(a, b):
    if b == 0: return (1, 0, a)
    x, y, g = ext_gcd(b, a % b)
    return (y, x - (a // b) * y, g)

random.seed(95)
viol = []; ratios = []; frozen = 0; total = 0; glue_fail = 0; sq_fail = 0
for trial in range(400):
    while True:
        p = random.randint(2, 300); q = random.randint(1, 300)
        if gcd(p, q) == 1: break
    n = p * p + q * q
    N = (q * pow(p, -1, n)) % n
    if (N * N + 1) % n: sq_fail += 1
    # standard glue: w = (a, b) with a p - b q = 1 ; position of w along (q, p) in lattice units: (a q + b p)/n
    a, bneg, g = ext_gcd(p, q)   # a p + bneg q = 1  -> b = -bneg
    b = -bneg
    assert a * p - b * q == 1
    if ((a * q + b * p) - N) % n: glue_fail += 1
    sn = mp.sqrt(n)
    for k1 in range(-8, 9):
        for k2 in range(-8, 9):
            if k1 == 0 and k2 == 0: continue
            total += 1
            A = k1 * n + k2 * N
            val = A / sn
            j = int(mp.nint(val))
            dist = abs(val - j)
            D = A * A - j * j * n
            assert (D + k2 * k2) % n == 0
            formula = abs(D) / (sn * abs(A + j * sn)) if (A + j * sn) != 0 else mp.mpf(0)
            if abs(dist - formula) > mp.mpf(10) ** -40: viol.append(('formula', p, q, k1, k2))
            if D == -k2 * k2:
                frozen += 1
                continue
            if abs(D) < n - k2 * k2: viol.append(('gap', p, q, k1, k2, int(D)))
            K = abs(k1) + abs(k2)
            bound = (1 - mp.mpf(k2 * k2) / n) / ((2 * K) * sn + 1)
            if k2 * k2 <= n / 2:
                ratios.append(float(dist / bound))
                if dist < bound: viol.append(('bound', p, q, k1, k2, float(dist), float(bound)))
out = dict(directions=400, pairs=total, frozen_pairs=frozen, violations=viol[:20], nviol=len(viol),
           min_ratio=min(ratios), glue_fail=glue_fail, sq_fail=sq_fail)
print(json.dumps(out, indent=1))
json.dump(out, open('dichotomy.json', 'w'), indent=1)
