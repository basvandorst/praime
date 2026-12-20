from decimal import Decimal, getcontext

getcontext().prec = 400


def mobius(m):
    r = 1
    d = 2
    while d * d <= m:
        if m % d == 0:
            m //= d
            if m % d == 0:
                return 0
            r = -r
        d += 1
    if m > 1:
        r = -r
    return r


def nirr(d):
    s = 0
    for e in range(1, d + 1):
        if d % e == 0:
            s += mobius(e) * (1 << (d // e))
    return s // d


def tail(dmax):
    total = Decimal(0)
    for d in range(3, dmax + 1):
        q = Decimal(1) / (Decimal(2) ** d)
        ratio = (1 - 4 * q) / (1 - q) ** 4
        total += Decimal(nirr(d)) * ratio.ln()
    return total.exp()


for dmax in (40, 60, 100, 200, 400):
    print(dmax, tail(dmax))

for d in range(3, 12):
    print("I(%d) = %d" % (d, nirr(d)))
