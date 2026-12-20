import sys
sys.dont_write_bytecode = True

def deg(a):
    return a.bit_length() - 1

def mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r

def divmod2(a, m):
    q = 0
    dm = deg(m)
    while a and deg(a) >= dm:
        s = deg(a) - dm
        q ^= 1 << s
        a ^= m << s
    return q, a

def mod(a, m):
    return divmod2(a, m)[1]

def gcd(a, b):
    while b:
        a, b = b, mod(a, b)
    return a

def inv(a, m):
    r0, r1, s0, s1 = m, mod(a, m), 0, 1
    while r1:
        q, r = divmod2(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, s0 ^ mul(q, s1)
    if r0 != 1:
        return None
    return mod(s0, m)

def mulmod(a, b, m):
    return mod(mul(a, b), m)

def hasse(c, k):
    r = 0
    i = k
    while c >> i:
        if (c >> i) & 1 and (i & k) == k:
            r ^= 1 << (i - k)
        i += 1
    return r

def deriv(c):
    return hasse(c, 1)

def sqrt_poly(c):
    r = 0
    i = 0
    while c >> (2 * i):
        if (c >> (2 * i)) & 1:
            r |= 1 << i
        i += 1
    return r

def split_ab(c):
    a = 0
    b = 0
    i = 0
    while c >> i:
        if (c >> i) & 1:
            if i % 2 == 0:
                a |= 1 << (i // 2)
            else:
                b |= 1 << (i // 2)
        i += 1
    return a, b

def nfactors_sqfree(f):
    n = 0
    g = f
    x = 2
    d = 0
    while deg(g) > 0:
        d += 1
        if 2 * d > deg(g):
            n += 1
            break
        x = mulmod(x, x, g)
        h = gcd(x ^ 2, g)
        if deg(h) > 0:
            n += deg(h) // d
            g = divmod2(g, h)[0]
            x = mod(x, g)
    return n

def mu(f):
    if gcd(f, deriv(f)) != 1:
        return 0
    return -1 if nfactors_sqfree(f) % 2 else 1

def trace(z, f):
    n = deg(f)
    s = 0
    y = mod(z, f)
    for i in range(n):
        s ^= (y >> i) & 1
        y = mod(y << 1, f)
    return s
