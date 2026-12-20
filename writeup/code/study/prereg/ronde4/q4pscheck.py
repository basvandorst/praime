import sys
from decimal import Decimal, getcontext

getcontext().prec = 200


def deg(a):
    return a.bit_length() - 1


def rem(f, g):
    dg = deg(g)
    while deg(f) >= dg:
        f ^= g << (deg(f) - dg)
    return f


def irreducibles(dmax):
    out = {d: [] for d in range(1, dmax + 1)}
    for d in range(1, dmax + 1):
        for low in range(1 << d):
            f = (1 << d) | low
            ok = True
            for e in range(1, d // 2 + 1):
                for p in out[e]:
                    if rem(f, p) == 0:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                out[d].append(f)
    return out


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
    return sum(mobius(e) * (1 << (d // e)) for e in range(1, d + 1) if d % e == 0) // d


def logtail(dlo, dhi):
    t = Decimal(0)
    for d in range(dlo, dhi + 1):
        q = Decimal(1) / (Decimal(2) ** d)
        t += Decimal(nirr(d)) * ((1 - 4 * q) / (1 - q) ** 4).ln()
    return t


DMAX = 14
PRIMES = irreducibles(DMAX)
TAILFROM = logtail(DMAX + 1, 400).exp()


def s4_enumerate(h, k):
    m = h ^ k
    s = Decimal(1)
    for d in range(1, DMAX + 1):
        q = Decimal(1) / (Decimal(2) ** d)
        for p in PRIMES[d]:
            nu = len({0, rem(h, p), rem(k, p), rem(m, p)})
            s *= (1 - nu * q) / (1 - q) ** 4
            if s == 0:
                return Decimal(0)
    return s * TAILFROM


if __name__ == "__main__":
    for line in sys.stdin:
        parts = line.split()
        if len(parts) < 2:
            continue
        h, k = int(parts[0]), int(parts[1])
        print("%d %d %.12f" % (h, k, s4_enumerate(h, k)))
