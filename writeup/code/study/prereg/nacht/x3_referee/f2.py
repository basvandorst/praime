def clmul(a, b):
    if a.bit_length() < b.bit_length():
        a, b = b, a
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
    return r


def pmod2(a, m):
    dm = m.bit_length()
    while True:
        da = a.bit_length()
        if da < dm:
            return a
        a ^= m << (da - dm)


def pdiv2(a, m):
    dm = m.bit_length()
    qt = 0
    while True:
        da = a.bit_length()
        if da < dm:
            return qt, a
        s = da - dm
        qt |= 1 << s
        a ^= m << s


def gcd2(a, b):
    while b:
        a, b = b, pmod2(a, b)
    return a


def deriv2(f):
    return (f >> 1) & int('01' * ((f.bit_length() + 2) // 2), 2) if f else 0


def sqrt2(f):
    r = 0
    i = 0
    while f:
        if f & 1:
            r |= 1 << i
        f >>= 2
        i += 1
    return r


def nfac_sqfree2(h):
    n = h.bit_length() - 1
    if n <= 1:
        return n
    piv = {}
    rk = 0
    cur = 1
    top = 1 << n
    for i in range(n):
        v = cur ^ (1 << i)
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                rk += 1
                break
        cur <<= 2
        if cur & (top << 1):
            cur ^= h << 1
        if cur & top:
            cur ^= h
    return n - rk


def omega2(f):
    if f.bit_length() <= 1:
        return 0
    df = deriv2(f)
    if not df:
        return 2 * omega2(sqrt2(f))
    g = gcd2(f, df)
    if g == 1:
        return nfac_sqfree2(f)
    return omega2(g) + omega2(pdiv2(f, g)[0])


def compose2(F, L):
    r = 0
    for i in range(F.bit_length() - 1, -1, -1):
        r = clmul(r, L)
        if (F >> i) & 1:
            r ^= 1
    return r


def lam2(f):
    return -1 if omega2(f) & 1 else 1
