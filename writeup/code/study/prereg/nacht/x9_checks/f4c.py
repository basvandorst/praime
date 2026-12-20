from f2c import mul as mul2, sq, deriv, psqrt

INV = {1: 1, 2: 3, 3: 2}
ONE = (1, 0)
X = (2, 0)


def deg4(p):
    return max(p[0].bit_length(), p[1].bit_length()) - 1


def add(a, b):
    return (a[0] ^ b[0], a[1] ^ b[1])


def scal(c, p):
    if c == 0:
        return (0, 0)
    if c == 1:
        return p
    if c == 2:
        return (p[1], p[0] ^ p[1])
    return (p[0] ^ p[1], p[0])


def coef(p, i):
    return (p[0] >> i & 1) | ((p[1] >> i & 1) << 1)


def shift(p, s):
    return (p[0] << s, p[1] << s)


def mul(a, b):
    A = mul2(a[0], b[0])
    B = mul2(a[1], b[1])
    C = mul2(a[0] ^ a[1], b[0] ^ b[1])
    return (A ^ B, C ^ A)


def pdivmod4(a, m):
    dm = deg4(m)
    li = INV[coef(m, dm)]
    mm = scal(li, m)
    q = (0, 0)
    while deg4(a) >= dm:
        da = deg4(a)
        c = coef(a, da)
        s = da - dm
        q = add(q, shift(scal(c, ONE), s))
        a = add(a, shift(scal(c, mm), s))
    return scal(li, q), a


def pmod4(a, m):
    return pdivmod4(a, m)[1]


def gcd4(a, b):
    while deg4(b) >= 0:
        a, b = b, pmod4(a, b)
    return scal(INV[coef(a, deg4(a))], a)


def sq4(p):
    return (sq(p[0]) ^ sq(p[1]), sq(p[1]))


def deriv4(p):
    return (deriv(p[0]), deriv(p[1]))


def sqrt4(g):
    return (psqrt(g[0] ^ g[1]), psqrt(g[1]))


def count_sf4(g):
    n = 0
    h = X
    j = 1
    while deg4(g) >= 2 * j:
        h = pmod4(sq4(pmod4(sq4(h), g)), g)
        f = gcd4(g, add(h, X))
        if deg4(f) > 0:
            n += deg4(f) // j
            g = pdivmod4(g, f)[0]
            h = pmod4(h, g)
        j += 1
    if deg4(g) > 0:
        n += 1
    return n


def omega4(g):
    if deg4(g) <= 0:
        return 0
    dg = deriv4(g)
    if deg4(dg) < 0:
        return 2 * omega4(sqrt4(g))
    c = gcd4(g, dg)
    return count_sf4(pdivmod4(g, c)[0]) + omega4(c)


def lam4(g):
    return -1 if omega4(g) % 2 else 1


def compose4(F, L):
    r = (0, 0)
    for i in range(deg4(F), -1, -1):
        r = add(mul(r, L), scal(coef(F, i), ONE))
    return r


def from_digits(ds):
    p0 = 0
    p1 = 0
    for i, c in enumerate(ds):
        p0 |= (c & 1) << i
        p1 |= (c >> 1) << i
    return (p0, p1)


def monics(k):
    for n in range(4 ** k):
        ds = []
        for _ in range(k):
            ds.append(n & 3)
            n >>= 2
        yield from_digits(ds + [1])


def bareiss4(m):
    m = [row[:] for row in m]
    n = len(m)
    prev = ONE
    for k in range(n - 1):
        if deg4(m[k][k]) < 0:
            for i in range(k + 1, n):
                if deg4(m[i][k]) >= 0:
                    m[k], m[i] = m[i], m[k]
                    break
            else:
                return (0, 0)
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = pdivmod4(add(mul(m[i][j], m[k][k]), mul(m[i][k], m[k][j])), prev)[0]
        prev = m[k][k]
    return m[n - 1][n - 1]


def resultant_R4(L):
    A = sqrt4(deriv4(L))
    a = deg4(A)
    if a == 0:
        return A, ONE
    A = scal(INV[coef(A, a)], A)
    cols = [pmod4(mul(shift(ONE, j), L), A) for j in range(a)]
    m = [[add(scal(coef(cols[j], i), ONE), X if i == j else (0, 0)) for j in range(a)] for i in range(a)]
    return A, bareiss4(m)
