import math


def load(path):
    rows = {}
    with open(path) as fh:
        for line in fh:
            p = line.split()
            n, k, r = int(p[0]), int(p[1]), int(p[2])
            pat = [] if r < 0 else [int(x) for x in p[3].split('.')]
            rows[(n, k)] = (r, pat)
    return rows


def swan_odd(n, k):
    if n % 2 == 0 and k % 2 == 0:
        return None
    if n % 2 == 1 and k % 2 == 1:
        k = n - k
    if n % 2 == 0:
        even = n != 2 * k and (n * k // 2) % 4 in (0, 1)
        return not even
    if (2 * n) % k != 0:
        even = n % 8 in (3, 5)
    else:
        even = n % 8 in (1, 7)
    return not even


def small_irreducibles(dmax):
    out = []
    for d in range(1, dmax + 1):
        for c in range(1 << d):
            g = c | (1 << d)
            if all(pmod(g, h) != 0 for h in out if 2 * h.bit_length() - 2 <= d):
                out.append(g)
    return out


def pmod(a, b):
    db = b.bit_length() - 1
    while a and a.bit_length() - 1 >= db:
        a ^= b << (a.bit_length() - 1 - db)
    return a


def mulmod(a, b, g):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> (g.bit_length() - 1) & 1:
            a ^= g
    return r


def powt(e, g):
    r, base = 1, pmod(2, g)
    while e:
        if e & 1:
            r = mulmod(r, base, g)
        base = mulmod(base, base, g)
        e >>= 1
    return r


def order_t(g):
    d = g.bit_length() - 1
    m = (1 << d) - 1
    o = m
    for p in prime_factors(m):
        while o % p == 0 and powt(o // p, g) == 1:
            o //= p
    return o


def prime_factors(m):
    out, p = [], 2
    while p * p <= m:
        if m % p == 0:
            out.append(p)
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        out.append(m)
    return out


def primes_upto(m):
    s = bytearray([1]) * (m + 1)
    s[0] = s[1] = 0
    for i in range(2, int(m ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(m + 1) if s[i]]
