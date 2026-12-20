import random

MODS = {1: 0b11, 2: 0b111, 3: 0b1011}


def cmul(a, b):
    if a.bit_length() < b.bit_length():
        a, b = b, a
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def spread(a):
    r = 0
    i = 0
    while a:
        if a & 1:
            r |= 1 << (2 * i)
        a >>= 1
        i += 1
    return r


def unspread(a):
    r = 0
    i = 0
    while a:
        if a & 1:
            r |= 1 << i
        a >>= 2
        i += 1
    return r


class Field:
    def __init__(self, r):
        self.r = r
        self.q = 1 << r
        q = self.q
        m = MODS[r]
        self.mt = [[0] * q for _ in range(q)]
        for x in range(q):
            for y in range(q):
                p = cmul(x, y)
                for k in range(2 * r, r - 1, -1):
                    if p >> k & 1:
                        p ^= m << (k - r)
                self.mt[x][y] = p
        self.inv = [0] * q
        for x in range(1, q):
            for y in range(1, q):
                if self.mt[x][y] == 1:
                    self.inv[x] = y
        self.sqt = [self.mt[x][x] for x in range(q)]
        self.sqrt = [0] * q
        for x in range(q):
            self.sqrt[self.sqt[x]] = x
        self.tr = []
        for x in range(q):
            s = 0
            y = x
            for _ in range(r):
                s ^= y
                y = self.mt[y][y]
            self.tr.append(s)
        self.wpow = [self.mt_pow(i) for i in range(2 * r)]

    def mt_pow(self, i):
        x = 1
        for _ in range(i):
            x = self.mt[x][2 if self.r > 1 else 1]
        return x

    def chi(self, x):
        return -1 if self.tr[x] else 1

    def zero(self):
        return [0] * self.r

    def deg(self, p):
        return max(x.bit_length() for x in p) - 1

    def coef(self, p, i):
        c = 0
        for j in range(self.r):
            c |= (p[j] >> i & 1) << j
        return c

    def mono(self, c, s):
        return [((c >> j) & 1) << s for j in range(self.r)]

    def add(self, a, b):
        return [x ^ y for x, y in zip(a, b)]

    def from_coeffs(self, cs):
        p = self.zero()
        for i, c in enumerate(cs):
            for j in range(self.r):
                if c >> j & 1:
                    p[j] |= 1 << i
        return p

    def coeffs(self, p):
        return [self.coef(p, i) for i in range(self.deg(p) + 1)]

    def mul(self, a, b):
        r = self.r
        acc = [0] * (2 * r - 1)
        for i in range(r):
            if not a[i]:
                continue
            for j in range(r):
                if b[j]:
                    acc[i + j] ^= cmul(a[i], b[j])
        out = [0] * r
        for k in range(2 * r - 1):
            if acc[k]:
                w = self.wpow[k]
                for j in range(r):
                    if w >> j & 1:
                        out[j] ^= acc[k]
        return out

    def scal(self, c, p):
        out = [0] * self.r
        for k in range(self.r):
            if p[k]:
                w = self.mt[c][1 << k]
                for j in range(self.r):
                    if w >> j & 1:
                        out[j] ^= p[k]
        return out

    def sq(self, p):
        out = [0] * self.r
        for k in range(self.r):
            if p[k]:
                s = spread(p[k])
                w = self.wpow[2 * k]
                for j in range(self.r):
                    if w >> j & 1:
                        out[j] ^= s
        return out

    def divmod(self, a, m):
        dm = self.deg(m)
        li = self.inv[self.coef(m, dm)]
        mm = self.scal(li, m)
        qc = {}
        a = a[:]
        da = self.deg(a)
        while da >= dm:
            c = self.coef(a, da)
            if c:
                s = da - dm
                qc[s] = c
                sh = self.scal(c, mm)
                for j in range(self.r):
                    a[j] ^= sh[j] << s
            da -= 1
        q = self.zero()
        for s, c in qc.items():
            q = self.add(q, self.mono(c, s))
        return self.scal(li, q), a

    def mod(self, a, m):
        return self.divmod(a, m)[1]

    def monic(self, p):
        return self.scal(self.inv[self.coef(p, self.deg(p))], p)

    def gcd(self, a, b):
        while self.deg(b) >= 0:
            a, b = b, self.mod(a, b)
        return self.monic(a)

    def deriv(self, p):
        mask = 0
        n = max(x.bit_length() for x in p)
        for i in range(1, n, 2):
            mask |= 1 << i
        return [(x & mask) >> 1 for x in p]

    def psqrt(self, p):
        planes = [unspread(x) for x in p]
        out = [0] * self.r
        for k in range(self.r):
            if planes[k]:
                w = self.sqrt[1 << k]
                for j in range(self.r):
                    if w >> j & 1:
                        out[j] ^= planes[k]
        return out

    def compose(self, F, L):
        r = self.zero()
        for i in range(self.deg(F), -1, -1):
            r = self.add(self.mul(r, L), self.mono(self.coef(F, i), 0))
        return r

    def frob(self, h, g):
        for _ in range(self.r):
            h = self.mod(self.sq(h), g)
        return h

    def count_sf(self, g):
        n = 0
        X = self.mono(1, 1)
        h = X
        j = 1
        while self.deg(g) >= 2 * j:
            h = self.frob(h, g)
            f = self.gcd(g, self.add(h, X))
            if self.deg(f) > 0:
                n += self.deg(f) // j
                g = self.divmod(g, f)[0]
                h = self.mod(h, g)
            j += 1
        if self.deg(g) > 0:
            n += 1
        return n

    def omega(self, g):
        if self.deg(g) <= 0:
            return 0
        dg = self.deriv(g)
        if self.deg(dg) < 0:
            return 2 * self.omega(self.psqrt(g))
        c = self.gcd(g, dg)
        return self.count_sf(self.divmod(g, c)[0]) + self.omega(c)

    def lam(self, g):
        return -1 if self.omega(g) % 2 else 1

    def charpoly(self, M):
        n = len(M)
        H = [row[:] for row in M]
        mt = self.mt
        for m in range(1, n - 1):
            piv = None
            for i in range(m, n):
                if H[i][m - 1]:
                    piv = i
                    break
            if piv is None:
                continue
            if piv != m:
                H[piv], H[m] = H[m], H[piv]
                for row in H:
                    row[piv], row[m] = row[m], row[piv]
            iv = self.inv[H[m][m - 1]]
            for i in range(m + 1, n):
                u = mt[H[i][m - 1]][iv]
                if not u:
                    continue
                for j in range(n):
                    H[i][j] ^= mt[u][H[m][j]]
                for j in range(n):
                    H[j][m] ^= mt[u][H[j][i]]
        p = [[1]]
        for k in range(n):
            cur = [0] + p[k]
            for i in range(len(p[k])):
                cur[i] ^= mt[H[k][k]][p[k][i]]
            prod = 1
            for i in range(k - 1, -1, -1):
                prod = mt[prod][H[i + 1][i]]
                c = mt[H[i][k]][prod]
                if c:
                    for idx, v in enumerate(p[i]):
                        cur[idx] ^= mt[c][v]
            p.append(cur)
        return p[n]

    def resultant_R(self, L):
        A = self.psqrt(self.deriv(L))
        a = self.deg(A)
        if a == 0:
            return A, a, self.mono(1, 0)
        cols = []
        for j in range(a):
            c = self.mod(self.mul(self.mono(1, j), L), A)
            cols.append([self.coef(c, i) for i in range(a)])
        M = [[cols[j][i] for j in range(a)] for i in range(a)]
        return A, a, self.from_coeffs(self.charpoly(M))

    def rand_L(self, rng, d):
        cs = [rng.randrange(self.q) for _ in range(d)] + [1]
        return self.from_coeffs(cs)

    def chi_b0(self, L):
        d = self.deg(L)
        A, a, R = self.resultant_R(L)
        F = self.monic(self.add(self.mono(1, 0), self.mul(self.mono(1, 1), self.sq(R))))
        return self.lam(self.compose(F, L)) * self.lam(F) ** d, a, R, F
