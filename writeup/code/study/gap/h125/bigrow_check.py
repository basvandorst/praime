#!/usr/bin/env python3
"""gapH125: windows built to contain multiples of large squares s^2 (s > x^(1/4)), so the T-difference and bisection path runs."""
import sys, os, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gaprun2, sympy
random.seed(11)
bad = 0; n = 0; big = 0
for X0 in (10 ** 8, 10 ** 10):
    for _ in range(25):
        s = random.randrange(int(X0 ** 0.3), int(X0 ** 0.45))
        m = random.randrange(X0 // (s * s), 2 * X0 // (s * s) + 1)
        x = s * s * m + random.randrange(0, 2); h = random.choice([1, 2, 3, 5])
        p = x - h
        gaprun2.BIG_ROWS = 0
        v = gaprun2.window_parity(p, h); big += gaprun2.BIG_ROWS
        truth = sum(1 for y in range(p + 1, p + h + 1) if sympy.isprime(y) or (sympy.perfect_power(y) and sympy.isprime(sympy.perfect_power(y)[0]))) & 1
        n += 1; bad += (v != truth)
        if v != truth: print('MISMATCH', p, h, v, truth)
print('forced big-row windows: %d/%d agree, big rows located: %d' % (n - bad, n, big))
