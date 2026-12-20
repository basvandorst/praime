PHI15 = [1, -1, 0, 1, -1, 1, 0, -1, 1]


def red(v):
    v = v[:]
    for i in range(len(v) - 1, 7, -1):
        c = v[i]
        if c:
            for j, pc in enumerate(PHI15):
                v[i - 8 + j] -= c * pc
    return v[:8] + [0] * 0


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return red(out)


def zeta(k):
    v = [0] * 15
    v[k % 15] = 1
    return red(v)


def add(*vs):
    return [sum(t) for t in zip(*vs)]


def deg(a):
    return a.bit_length() - 1


def pmod(a, p):
    while a and deg(a) >= deg(p):
        a ^= p << (deg(a) - deg(p))
    return a


def mulmod(a, b, p):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> deg(p) & 1:
            a ^= p
    return r


results = []
for P in (0b10011, 0b11001, 0b11111):
    for g in range(2, 16):
        x, seen = 1, set()
        for _ in range(15):
            seen.add(x)
            x = mulmod(x, g, P)
        if len(seen) == 15:
            break
    log, x = {}, 1
    for l in range(15):
        log[x] = l
        x = mulmod(x, g, P)
    for j in (1, 2, 4, 7, 8, 11, 13, 14):
        c = [[0] * 8 for _ in range(4)]
        for f in range(1, 16):
            c[deg(f)] = add(c[deg(f)], zeta(j * log[pmod(f, P)]))
        one = zeta(0)
        a = add(c[1], one)
        b = [-t for t in c[3]]
        check_l1 = add(one, c[1], c[2], c[3])
        a2 = mul(a, a)
        hits = []
        for e in (1, 2):
            k = add(zeta(0), zeta(0), zeta(3 * e), zeta(-3 * e))
            if add(a2, [-t for t in mul(k, b)]) == [0] * 8:
                hits.append(e)
        results.append((bin(P)[2:], j, check_l1 == [0] * 8, hits))
for r in results:
    print("P=%s chi^%d  L(1)=0: %s  a^2 = (2+z5^e+z5^-e) b for e in %s" % r)
print("all 24 hold:", all(r[2] and len(r[3]) == 1 for r in results))
