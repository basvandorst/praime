def deg(a):
    return a.bit_length() - 1
def pmod(a, b):
    db = deg(b)
    while a and deg(a) >= db:
        a ^= b << (deg(a) - db)
    return a
def pmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def pgcd(a, b):
    while b:
        a, b = b, pmod(a, b)
    return a
def pdiv(a, b):
    q = 0; db = deg(b)
    while a and deg(a) >= db:
        s = deg(a) - db; q |= 1 << s; a ^= b << s
    return q
def deriv(f):
    d = 0
    for i in range(1, deg(f) + 1, 2):
        if f >> i & 1: d |= 1 << (i - 1)
    return d
def factor_count(f):
    if pgcd(f, deriv(f)) != 1: return -1
    r = 0; x = 2; i = 0
    while 2 * (i + 1) <= deg(f):
        i += 1
        x = pmod(pmul(x, x), f)
        g = pgcd(f, x ^ 2)
        if deg(g) > 0:
            r += deg(g) // i
            f = pdiv(f, g); x = pmod(x, f)
    if deg(f) > 0: r += 1
    return r
def from_exps(ex):
    f = 0
    for e in ex: f ^= 1 << e
    return f
