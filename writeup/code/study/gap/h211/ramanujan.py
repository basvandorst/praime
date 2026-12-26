#!/usr/bin/env python3
"""h211 P5: the only mod-k structure in Theorem N's weights is an additive character.
(a) G_m(I, j/k) = sum_{x in I} e(-m j x / k) depends on j only through m j mod k;
(b) the complete sum over j coprime to k is the Ramanujan sum c_k(m x), no inverse jbar occurs.
Usage: ramanujan.py rows.json"""
import sys, json, cmath
from math import gcd
from sympy import mobius, divisors

rows = json.load(open(sys.argv[1]))['rows']
e = lambda t: cmath.exp(2j * cmath.pi * t)

def G(x0, x1, m, j, k):
    return sum(e(-m * j * x / k) for x in range(x0, x1 + 1))

# (a) dependence on j only through m j mod k
worst_a, tested_a = 0.0, 0
for r in rows:
    k, j, x0, x1 = r['k'], r['j'], r['x0'], r['x1']
    if k > 40:
        continue
    for m in range(1, 6):
        t = (m * j) % k
        g0 = G(x0, x1, m, j, k)
        for jp in range(k):                       # every j' with m j' = m j (mod k)
            if (m * jp) % k == t and jp != j:
                worst_a = max(worst_a, abs(G(x0, x1, m, jp, k) - g0)); tested_a += 1

# (b) the complete j-sum is the Ramanujan sum
def ramanujan(k, q):
    return sum(d * mobius(k // d) for d in divisors(k) if q % (k // d) == 0 or True and q % d == 0) \
        if False else sum(d * mobius(k // d) for d in divisors(gcd(k, q)))

worst_b, tested_b = 0.0, 0
for k in range(2, 41):
    for q in (1, 2, 3, 5, 7, 12, 30, 97, 1000, 5001):
        s = sum(e(-j * q / k) for j in range(k) if gcd(j, k) == 1)
        worst_b = max(worst_b, abs(s - complex(ramanujan(k, q)))); tested_b += 1

print(json.dumps(dict(tested_a=tested_a, worst_a=worst_a, tested_b=tested_b, worst_b=worst_b,
                      rows=len(rows)), indent=1))
