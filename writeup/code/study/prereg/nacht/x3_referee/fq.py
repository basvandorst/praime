import random

MODS = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011}


class Field:
    def __init__(self, r):
        self.r = r
        self.q = 1 << r
        q = self.q
        mod = MODS[r]
        self.mul = [[0] * q for _ in range(q)]
        for a in range(q):
            for b in range(q):
                x, y, p = a, b, 0
                while y:
                    if y & 1:
                        p ^= x
                    y >>= 1
                    x <<= 1
                    if x & q:
                        x ^= mod
                p &= q - 1
                self.mul[a][b] = p
        self.inv = [0] * q
        for a in range(1, q):
            for b in range(1, q):
                if self.mul[a][b] == 1:
                    self.inv[a] = b
        self.sqrt = [0] * q
        for a in range(q):
            self.sqrt[self.mul[a][a]] = a
        self.tr = [0] * q
        for a in range(q):
            s, x = 0, a
            for _ in range(r):
                s ^= x
                x = self.mul[x][x]
            self.tr[a] = s


def trim(f):
    while f and f[-1] == 0:
        f.pop()
    return f


def deg(f):
    return len(f) - 1


def padd(f, g):
    if len(f) < len(g):
        f, g = g, f
    h = list(f)
    for i, c in enumerate(g):
        h[i] ^= c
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


def pscale(K, c, f):
    row = K.mul[c]
    return trim([row[a] for a in f])


def pdivmod(K, f, g):
    f = list(f)
    dg = deg(g)
    if deg(f) < dg:
        return [], f
    li = K.inv[g[-1]]
    qt = [0] * (deg(f) - dg + 1)
    M = K.mul
    for i in range(deg(f) - dg, -1, -1):
        c = f[i + dg]
        if c:
            c = M[c][li]
            qt[i] = c
            row = M[c]
            for j, b in enumerate(g):
                if b:
                    f[i + j] ^= row[b]
    return trim(qt), trim(f[:dg])


def pmod(K, f, g):
    return pdivmod(K, f, g)[1]


def monic(K, f):
    return pscale(K, K.inv[f[-1]], f)


def pgcd(K, f, g):
    while g:
        f, g = g, pmod(K, f, g)
    return monic(K, f) if f else f


def pegcd(K, f, g):
    r0, r1, s0, s1 = f, g, [1], []
    while r1:
        qt, rr = pdivmod(K, r0, r1)
        r0, r1 = r1, rr
        s0, s1 = s1, padd(s0, pmul(K, qt, s1))
    return r0, s0


def pinvmod(K, a, m):
    g, s = pegcd(K, a, m)
    if deg(g) != 0:
        return None
    s = pmod(K, s, m)
    return pscale(K, K.inv[g[0]], s)


def pderiv(f):
    return trim([f[i] if i % 2 == 1 else 0 for i in range(1, len(f))])


def hasse(f, j):
    out = []
    for i in range(j, len(f)):
        out.append(f[i] if (i & j) == j else 0)
    return trim(out)


def ppow(K, f, e):
    r = [1]
    for _ in range(e):
        r = pmul(K, r, f)
    return r


def compose(K, F, L):
    r = []
    for c in reversed(F):
        r = pmul(K, r, L)
        r = padd(r, [c]) if c else r
    return r


def psqrt(K, f):
    return trim([K.sqrt[f[i]] for i in range(0, len(f), 2)])


def rank_f2(rows):
    piv = {}
    rk = 0
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                rk += 1
                break
    return rk


def nfactors_sqfree(K, h):
    n = deg(h)
    if n <= 1:
        return n
    q, r = K.q, K.r
    hm = monic(K, h)
    xq = pmod(K, [0] * q + [1], hm)
    rows = []
    cur = [1]
    M = K.mul
    for i in range(n):
        row = cur + [0] * (n - len(cur))
        row = list(row)
        row[i] ^= 1
        for j in range(r):
            b = 1 << j
            v = 0
            for t, c in enumerate(row):
                if c:
                    v |= M[b][c] << (t * r)
            rows.append(v)
        cur = pmod(K, pmul(K, cur, xq), hm)
    rk = rank_f2(rows)
    return n - rk // r


def omega(K, f):
    if deg(f) <= 0:
        return 0
    df = pderiv(f)
    if not df:
        return 2 * omega(K, psqrt(K, f))
    g = pgcd(K, f, df)
    if deg(g) == 0:
        return nfactors_sqfree(K, f)
    return omega(K, g) + omega(K, pdivmod(K, f, g)[0])


def lam(K, f):
    return -1 if omega(K, f) % 2 else 1


def irreducibles(K, maxdeg):
    out = []
    for dd in range(1, maxdeg + 1):
        for code in range(K.q ** dd):
            f = []
            c = code
            for _ in range(dd):
                f.append(c % K.q)
                c //= K.q
            f.append(1)
            if nfactors_sqfree(K, f) == 1 and deg(pgcd(K, f, pderiv(f))) == 0:
                out.append(f)
    return out


def factor(K, f, irr):
    f = monic(K, f)
    res = []
    for p in irr:
        if deg(f) < 2 * deg(p) and deg(f) >= 1:
            break
        e = 0
        while True:
            qt, rr = pdivmod(K, f, p)
            if rr:
                break
            f = qt
            e += 1
        if e:
            res.append((p, e))
    if deg(f) >= 1:
        found = False
        for i, (p, e) in enumerate(res):
            if p == f:
                res[i] = (p, e + 1)
                found = True
        if not found:
            res.append((f, 1))
    return res


def charpoly_mult(K, L, A):
    a = deg(A)
    Am = monic(K, A)
    Lm = pmod(K, L, Am)
    cols = []
    cur = [1]
    for i in range(a):
        v = pmod(K, pmul(K, Lm, cur), Am)
        cols.append(v + [0] * (a - len(v)))
        cur = pmul(K, cur, [0, 1])
    mat = [[[cols[j][i]] if cols[j][i] else [] for j in range(a)] for i in range(a)]
    for i in range(a):
        mat[i][i] = padd(mat[i][i], [0, 1])
    return det_poly(K, mat)


def det_poly(K, mat):
    n = len(mat)
    if n == 0:
        return [1]
    mat = [row[:] for row in mat]
    sign_den = [1]
    prev = [1]
    for k in range(n - 1):
        p = None
        for i in range(k, n):
            if mat[i][k]:
                p = i
                break
        if p is None:
            return []
        mat[k], mat[p] = mat[p], mat[k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = padd(pmul(K, mat[i][j], mat[k][k]), pmul(K, mat[i][k], mat[k][j]))
                qt, rr = pdivmod(K, num, prev)
                assert not rr
                mat[i][j] = qt
            mat[i][k] = []
        prev = mat[k][k]
    return mat[n - 1][n - 1]


def rand_poly(K, rng, dd, monic_=True):
    f = [rng.randrange(K.q) for _ in range(dd)]
    f.append(1 if monic_ else rng.randrange(1, K.q))
    return f



def vec_bits(K, coeffs, n):
    v = 0
    for i in range(n):
        c = coeffs[i] if i < len(coeffs) else 0
        v |= c << (i * K.r)
    return v
