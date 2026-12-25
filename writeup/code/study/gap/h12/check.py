"""Second check: pi(x;k,a) mod 2 by the lattice chain vs sympy primes, plain Python ints; plus the
cost at 1e8 (sieve-checked) and 1e9, 1e10 (ops only)."""
import sys, time
sys.path.insert(0, '/tmp/claude-1000/s/369893850648/scratchpad/gapH12')
from classlib import pi_class_parity, Stat
from sympy import primerange
import numpy as np
from math import isqrt

fails = 0; n = 0
for k, classes in ((3, (1, 2)), (4, (1, 3)), (5, (1, 2, 3, 4)), (12, (1, 5, 7, 11))):
    for x in (997, 5000, 31337, 100003, 500000):
        cnt = {a: 0 for a in classes}
        for p in primerange(2, x + 1):
            if p % k in cnt: cnt[p % k] += 1
        for a in classes:
            n += 1
            if pi_class_parity(x, a, k) != cnt[a] % 2: fails += 1
print("sympy checks:", n, "fails:", fails)

def sieve(nmax):
    s = np.ones(nmax + 1, dtype=bool); s[:2] = False
    for i in range(2, isqrt(nmax) + 1):
        if s[i]: s[i*i::i] = False
    return s
x = 10**8
S = sieve(x); ps = np.nonzero(S)[0]
for k, a in ((4, 1), (4, 3)):
    Stat.ops = 0; t0 = time.time(); par = pi_class_parity(x, a, k); dt = time.time() - t0
    true = int(np.sum(ps % k == a)) % 2
    print("x=1e8 k=%d a=%d parity=%d sieve=%d ops=%d ops/x^.5=%.3f time=%.1fs" % (k, a, par, true, Stat.ops, Stat.ops / x**0.5, dt))
del S, ps
for x in (10**9, 10**10):
    Stat.ops = 0; t0 = time.time(); par = pi_class_parity(x, 1, 4); dt = time.time() - t0
    print("x=%g k=4 a=1 parity=%d ops=%d ops/x^.5=%.3f time=%.1fs (unchecked)" % (x, par, Stat.ops, Stat.ops / x**0.5, dt))
