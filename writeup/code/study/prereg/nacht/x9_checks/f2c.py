import random
import sys



def spread_byte(i):
    r = 0
    for b in range(8):
        if i >> b & 1:
            r |= 1 << (2 * b)
    return r


SPREAD = [spread_byte(i) for i in range(256)]


def deg(a):
    return a.bit_length() - 1


def mul(a, b):
    if a.bit_length() < b.bit_length():
        a, b = b, a
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def sq(a):
    r = 0
    s = 0
    while a:
        r |= SPREAD[a & 255] << s
        a >>= 8
        s += 16
    return r


def pmod(a, m):
    dm = deg(m)
    while a and deg(a) >= dm:
        a ^= m << (deg(a) - dm)
    return a


def pdivmod(a, m):
    dm = deg(m)
    q = 0
    while a and deg(a) >= dm:
        s = deg(a) - dm
        q |= 1 << s
        a ^= m << s
    return q, a


def gcd(a, b):
    while b:
        a, b = b, pmod(a, b)
    return a


def deriv(a):
    r = 0
    i = 1
    a >>= 1
    while a:
        if a & 1:
            r |= 1 << (i - 1)
        a >>= 2
        i += 2
    return r


def psqrt(a):
    r = 0
    i = 0
    while a:
        if a & 1:
            r |= 1 << i
        a >>= 2
        i += 1
    return r


def compose(F, L):
    r = 0
    for i in range(deg(F), -1, -1):
        r = mul(r, L) ^ (F >> i & 1)
    return r


def count_squarefree(g):
    n = 0
    h = 2
    j = 1
    while deg(g) >= 2 * j:
        h = pmod(sq(h), g)
        f = gcd(g, h ^ 2)
        if deg(f) > 0:
            n += deg(f) // j
            g = pdivmod(g, f)[0]
            h = pmod(h, g)
        j += 1
    if deg(g) > 0:
        n += 1
    return n


def omega(g):
    if deg(g) <= 0:
        return 0
    dg = deriv(g)
    if dg == 0:
        return 2 * omega(psqrt(g))
    c = gcd(g, dg)
    return count_squarefree(pdivmod(g, c)[0]) + omega(c)


def lam(g):
    return -1 if omega(g) % 2 else 1


def bareiss_det(m):
    m = [row[:] for row in m]
    n = len(m)
    prev = 1
    for k in range(n - 1):
        if m[k][k] == 0:
            for i in range(k + 1, n):
                if m[i][k]:
                    m[k], m[i] = m[i], m[k]
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = pdivmod(mul(m[i][j], m[k][k]) ^ mul(m[i][k], m[k][j]), prev)[0]
        prev = m[k][k]
    return m[n - 1][n - 1]


def resultant_R(L):
    A = psqrt(deriv(L))
    a = deg(A)
    if a == 0:
        return A, 1
    cols = []
    for j in range(a):
        cols.append(pmod(mul(1 << j, L), A))
    m = [[(cols[j] >> i & 1) ^ (2 if i == j else 0) for j in range(a)] for i in range(a)]
    return A, bareiss_det(m)


def irreducibles(K):
    out = []
    for m in range(1, K + 1):
        for f in range(1 << m, 1 << (m + 1)):
            if gcd(f, deriv(f)) == 1 and count_squarefree(f) == 1:
                out.append(f)
    return out


def spf_table(K, irr):
    top = 1 << (K + 1)
    spf = [0] * top
    for P in irr:
        dp = deg(P)
        for G in range(1, 1 << (K - dp + 1)):
            F = mul(P, G)
            if F < top and spf[F] == 0:
                spf[F] = P
    return spf


def sign_tables(L, K, irr, spf):
    d = deg(L)
    lamP = {P: lam(compose(P, L)) for P in irr}
    top = 1 << (K + 1)
    lamFL = [0] * top
    lamF = [0] * top
    lamFL[1] = 1
    lamF[1] = 1
    for F in range(2, top):
        P = spf[F]
        G = pdivmod(F, P)[0]
        lamFL[F] = lamP[P] * lamFL[G]
        lamF[F] = -lamF[G]
    return lamP, lamFL, lamF


def rand_L(rng, d):
    return (1 << d) | rng.getrandbits(d)
