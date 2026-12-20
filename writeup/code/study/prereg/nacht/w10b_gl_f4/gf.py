import random

MODS = {1: 0b11, 2: 0b111, 3: 0b1011}


class Field:
    def __init__(self, r):
        self.r = r
        self.q = 1 << r
        q = self.q
        m = MODS[r]
        self.mul = [[0] * q for _ in range(q)]
        for a in range(q):
            for b in range(q):
                x = 0
                aa, bb = a, b
                while bb:
                    if bb & 1:
                        x ^= aa
                    aa <<= 1
                    bb >>= 1
                for i in range(2 * r, r - 1, -1):
                    if x >> i & 1:
                        x ^= m << (i - r)
                self.mul[a][b] = x
        self.inv = [0] * q
        for a in range(1, q):
            for b in range(1, q):
                if self.mul[a][b] == 1:
                    self.inv[a] = b
        self.sq = [self.mul[a][a] for a in range(q)]
        self.sqrt = [0] * q
        for a in range(q):
            self.sqrt[self.sq[a]] = a

    def tr(self, a):
        s, y = 0, a
        for _ in range(self.r):
            s ^= y
            y = self.sq[y]
        return s


def trim(f):
    while f and f[-1] == 0:
        f.pop()
    return f


def padd(f, g):
    n = max(len(f), len(g))
    h = [(f[i] if i < len(f) else 0) ^ (g[i] if i < len(g) else 0) for i in range(n)]
    return trim(h)


def pmul(K, f, g):
    if not f or not g:
        return []
    h = [0] * (len(f) + len(g) - 1)
    M = K.mul
    for i, a in enumerate(f):
        if a:
            row = M[a]
            for j, b in enumerate(g):
                if b:
                    h[i + j] ^= row[b]
    return trim(h)


def pdivmod(K, f, g):
    f = f[:]
    dg = len(g) - 1
    ig = K.inv[g[-1]]
    M = K.mul
    qt = [0] * max(len(f) - dg, 1)
    while len(f) - 1 >= dg and f:
        c = M[f[-1]][ig]
        s = len(f) - 1 - dg
        qt[s] = c
        row = M[c]
        for j, b in enumerate(g):
            if b:
                f[s + j] ^= row[b]
        trim(f)
    return trim(qt), f


def pmod(K, f, g):
    return pdivmod(K, f, g)[1]


def monic(K, f):
    if not f:
        return f
    i = K.inv[f[-1]]
    return [K.mul[i][a] for a in f]


def pgcd(K, f, g):
    while g:
        f, g = g, pmod(K, f, g)
    return monic(K, f)


def deriv(f):
    return trim([f[i] if i % 2 == 1 else 0 for i in range(1, len(f))])


def frob_mod(K, h, f):
    s = [0] * (2 * len(h) - 1) if h else []
    for i, a in enumerate(h):
        s[2 * i] = K.sq[a]
    return pmod(K, trim(s), f)


def omega_sqfree(K, f):
    n = len(f) - 1
    if n <= 0:
        return 0
    cnt = 0
    x = [0, 1]
    h = pmod(K, x, f)
    d = 0
    while 2 * (d + 1) <= len(f) - 1:
        d += 1
        for _ in range(K.r):
            h = frob_mod(K, h, f)
        g = pgcd(K, f, padd(h, x))
        if len(g) > 1:
            cnt += (len(g) - 1) // d
            f = pdivmod(K, f, g)[0]
            h = pmod(K, h, f)
    if len(f) > 1:
        cnt += 1
    return cnt


def omega(K, f):
    f = monic(K, trim(f[:]))
    if len(f) <= 1:
        return 0
    df = deriv(f)
    if not df:
        g = [K.sqrt[f[i]] for i in range(0, len(f), 2)]
        return 2 * omega(K, g)
    g = pgcd(K, f, df)
    if len(g) == 1:
        return omega_sqfree(K, f)
    return omega_sqfree(K, pdivmod(K, f, g)[0]) + omega(K, g)


def lam(K, f):
    return -1 if omega(K, f) % 2 else 1


def compose(K, F, L):
    res = []
    for a in reversed(F):
        res = padd(pmul(K, res, L), [a] if a else [])
    return res


def rand_monic(K, rng, k):
    return [rng.randrange(K.q) for _ in range(k)] + [1]
