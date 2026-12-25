#!/usr/bin/env python3
"""gapH125 checks: window parity (new row treatment) against sympy prime-power counts on random windows."""
import sys, os, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gaprun2, sympy
random.seed(5)
bad = 0; n = 0
for X0 in (10 ** 7, 10 ** 9, 10 ** 11):
    for _ in range(60):
        p = X0 + random.randrange(X0); h = random.choice([1, 2, 2, 3, 7, 20, 50])
        v = gaprun2.window_parity(p, h)
        truth = sum(1 for y in range(p + 1, p + h + 1) if sympy.perfect_power(y) and sympy.isprime(sympy.perfect_power(y)[0]) or sympy.isprime(y)) & 1
        n += 1; bad += (v != truth)
        if v != truth: print('MISMATCH', p, h, v, truth)
print('window parity vs sympy prime powers: %d/%d' % (n - bad, n))
