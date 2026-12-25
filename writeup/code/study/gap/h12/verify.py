"""Checks of the chain and of pi(x;k,a) mod 2 against a sieve.  Usage: python3 verify.py"""
import sys, time, random
import numpy as np
from math import isqrt, gcd
sys.path.insert(0, '/tmp/claude-1000/s/369893850648/scratchpad/gapH12')
from classlib import D_class, Sq_class, D_half_class, G_class, V_parity, pi_class_parity, sieve, Stat

def brute_D(Y, c, k):
    return sum(1 for u in range(1, Y + 1) for v in range(1, Y // u + 1) if (u * v - c) % k == 0)

def brute_V(x, a, k):
    return sum(1 for u in range(1, x + 1) for v in range(u + 1, x // u + 1) if gcd(u, v) == 1 and (u * v - a) % k == 0)

def brute_G(Z, c, k):
    t = 0
    for m in range(1, isqrt(Z) + 1):
        for u in range(1, Z // (m * m) + 1):
            for v in range(u + 1, Z // (m * m * u) + 1):
                if (u * v * m * m - c) % k == 0:
                    t += 1
    return t

def pp_brute(x, a, k, s):
    # prime powers <= x in class a
    ps = np.nonzero(s[:x + 1])[0]
    tot = 0
    for p in ps:
        q = int(p)
        while q <= x:
            if q % k == a % k: tot += 1
            q *= int(p)
    return tot

random.seed(1)
fails = 0; n = 0
S = sieve(10**7)
# (1) D_class (hull) vs brute, (2) D_half, G vs brute, (3) V_a = PP mod 2, V tower vs brute V
for k in (3, 4, 5, 8):
    for _ in range(25):
        c = random.choice([r for r in range(1, k) if gcd(r, k) == 1])
        Y = random.randint(1, 3000)
        n += 1; fails += brute_D(Y, c, k) != D_class(Y, c, k)
        Z = random.randint(1, 400)
        n += 1; fails += brute_G(Z, c, k) != G_class(Z, c, k)
        x = random.randint(2, 2000)
        bv = brute_V(x, c, k)
        n += 1; fails += (bv % 2) != V_parity(x, c, k)
        n += 1; fails += (bv % 2) != (pp_brute(x, c, k, S) % 2)
print("chain checks:", n, "fails:", fails)

# (4) pi(x;k,a) mod 2 vs sieve, k = 3, 4, 8; x = 10^3..10^7 and random x
cum = {}
fails2 = 0; n2 = 0
rows = []
for k in (3, 4, 8):
    classes = [r for r in range(1, k) if gcd(r, k) == 1]
    xs = [10**e for e in range(3, 8)] + [random.randint(10**3, 10**6) for _ in range(6)]
    for x in xs:
        for a in classes:
            Stat.ops = 0
            t0 = time.time()
            par = pi_class_parity(x, a, k)
            ops = Stat.ops; dt = time.time() - t0
            ps = np.nonzero(S[:x + 1])[0]
            true = int(np.sum(ps % k == a)) % 2
            n2 += 1; fails2 += (par != true)
            if x in (10**3, 10**4, 10**5, 10**6, 10**7) and a == classes[0]:
                rows.append((k, a, x, par, true, ops, dt))
print("pi(x;k,a) mod 2 checks:", n2, "fails:", fails2)
print("k a x parity sieve ops ops/x^(1/2) ops/x^(1/3) time")
for k, a, x, par, true, ops, dt in rows:
    print(k, a, x, par, true, ops, "%.3f" % (ops / x**0.5), "%.2f" % (ops / x**(1/3)), "%.2fs" % dt)
