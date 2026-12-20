import sys, math
sys.dont_write_bytecode = True
from decimal import Decimal, getcontext
from f2 import *
getcontext().prec = 60

def mob(n):
    r, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            r = -r
        p += 1
    return -r if n > 1 else r

def I(d):
    return sum(mob(d // e) * 2 ** e for e in range(1, d + 1) if d % e == 0) // d

logB = Decimal(0)
for d in range(2, 230):
    q = Decimal(2) ** d
    logB += I(d) * (q * (q - 2) / (q - 1) ** 2).ln()
B = logB.exp()
print('B =', B)

K = 44
L = [Decimal(0)] * (K + 1)
for d in range(2, K + 1):
    w = Decimal(1) / (Decimal(2) ** d - 2)
    j = 1
    while d * j <= K:
        L[d * j] += I(d) * (-1) ** (j + 1) * w ** j / j
        j += 1
a = [Decimal(0)] * (K + 1)
a[0] = Decimal(1)
for n in range(1, K + 1):
    a[n] = sum(i * L[i] * a[n - i] for i in range(1, n + 1)) / n

def T(k):
    return 4 * B * sum(a[n] * (2 ** (k - 2 - n) - 1) for n in range(0, k - 1))

def irreducible(f):
    dd = deg(f)
    x = 2
    for _ in range(dd // 2):
        x = mulmod(x, x, f)
        if gcd(x ^ 2, f) != 1:
            return False
    return dd >= 1

def prime_divisors(h):
    out = []
    p = 2
    while deg(h) > 0:
        if 2 * deg(p) > deg(h):
            out.append(h)
            break
        if irreducible(p) and mod(h, p) == 0:
            out.append(p)
            while mod(h, p) == 0:
                h = divmod2(h, p)[0]
        p += 1
    return out

def S(h):
    if mod(h, 2) or mod(h, 3):
        return Decimal(0)
    v = 4 * B
    for p in prime_divisors(h):
        if deg(p) >= 2:
            qq = Decimal(2) ** deg(p)
            v *= (qq - 1) / (qq - 2)
    return v

for k in range(3, 13):
    direct = sum(S(h) for h in range(1, 1 << k))
    print('k', k, 'direct - formula', float(direct - T(k)))
for k in range(3, K + 1):
    eps = T(k) - (2 ** k - k - 2)
    print('k %2d  eps_k % .6e   2^k eps_k % .6f' % (k, eps, eps * 2 ** k))
