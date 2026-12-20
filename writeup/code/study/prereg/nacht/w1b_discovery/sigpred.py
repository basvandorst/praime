import sys
from lib import loadD
def irreducibles(d):
    res = []
    for low in range(1 << d):
        f = (1 << d) | low
        if is_irr(f, d): res.append(f)
    return res
def pmulmod2(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def pmodp(a, b):
    db = b.bit_length() - 1
    while a and a.bit_length() - 1 >= db:
        a ^= b << (a.bit_length() - 1 - db)
    return a
def is_irr(f, d):
    x = 2
    for i in range(1, d // 2 + 1):
        x = pmodp(pmulmod2(x, x), f)
        g = gcd2(x ^ 2, f)
        if g != 1: return False
    return True
def gcd2(a, b):
    while b: a, b = b, pmodp(a, b)
    return a
def zmul(a, b, mod):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % mod
    return r
def teich(f, d, mod, steps):
    P = [(f >> i) & 1 for i in range(d + 1)]
    for _ in range(steps):
        Pm = [(-c if i % 2 else c) % mod for i, c in enumerate(P)]
        G = zmul(P, Pm, mod)
        sgn = 1 if d % 2 == 0 else -1
        P = [(sgn * G[2 * i]) % mod for i in range(d + 1)]
    return P
def zpow(P, e, mod):
    R = [1]
    for _ in range(e): R = zmul(R, P, mod)
    return R
def predict(n):
    a = (n & -n).bit_length() - 1
    s = a + 1
    mod = 1 << s
    total = [0] * (n + 1)
    for d in range(1, n):
        if n % d: continue
        for f in irreducibles(d):
            P = teich(f, d, mod, s + 2)
            Q = zpow(P, n // d, mod)
            for i, c in enumerate(Q): total[i] = (total[i] + d * c) % mod
    target = [0] * (n + 1)
    target[0] = (-1) ** (n + 1) % mod
    rest = [(target[i] - total[i]) % mod for i in range(n + 1)]
    unit = (n >> a)
    inv = pow(unit, -1, mod)
    sig = 0
    for i, c in enumerate(rest):
        c = (c * inv) % mod
        assert c % (1 << a) == 0, (n, i, c)
        if (c >> a) & 1: sig |= 1 << i
    return sig
def actual(n):
    D = loadD(n); s = 0
    for u, b in enumerate(D):
        if b: s ^= (1 << n) ^ 3 ^ (u << 1) ^ (u << 2)
    return s
if __name__ == '__main__':
    for n in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
        p = predict(n)
        if len(sys.argv) > 3:
            print(n, bin(p)); continue
        a = actual(n)
        print(n, p == a, bin(p), bin(a))
