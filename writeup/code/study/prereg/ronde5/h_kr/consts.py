from decimal import Decimal, getcontext
from fractions import Fraction
import sys

getcontext().prec = 50


def mobius(n):
    r, d = 1, 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            if n % d == 0:
                return 0
            r = -r
        d += 1
    if n > 1:
        r = -r
    return r


def irr(d):
    return sum(mobius(e) * 2 ** (d // e) for e in range(1, d + 1) if d % e == 0) // d


DMAX = 200


def log1p(x):
    if abs(x) > Decimal("0.01"):
        return (1 + x).ln()
    s, term, k = Decimal(0), x, 1
    while abs(term) > Decimal(10) ** -70:
        s += term / k
        k += 1
        term = -term * x
    return s


def euler(excess):
    s = Decimal(0)
    for d in range(2, DMAX + 1):
        s += irr(d) * log1p(excess(2 ** d))
    return 4 * s.exp()


S0 = euler(lambda q: -Decimal(1) / Decimal((q - 1) ** 2))
M = euler(lambda q: Decimal(1) / Decimal((q - 1) ** 3))


def x_coeffs(kmax):
    poly = [Fraction(0)] * (kmax + 1)
    poly[0] = Fraction(1)
    for d in range(2, kmax + 1):
        q = 2 ** d
        e = Fraction(2 * q - 3, (q - 2) ** 2)
        I = irr(d)
        new = [Fraction(0)] * (kmax + 1)
        c = Fraction(1)
        for j in range(0, kmax // d + 1):
            if j > I:
                break
            if j > 0:
                c = c * (I - j + 1) / j * e
            for k in range(0, kmax + 1 - d * j):
                if poly[k]:
                    new[k + d * j] += poly[k] * c
        poly = new
    return poly


def sumS2_over_S0sq(n, x):
    m = n - 2
    return sum(x[k] * (2 ** (m - k) - 1) for k in range(0, m))


if __name__ == "__main__":
    print("S0", S0)
    print("M ", M)
    x = x_coeffs(40)
    for n in range(8, 31):
        v = Decimal(sumS2_over_S0sq(n, x).numerator) / Decimal(sumS2_over_S0sq(n, x).denominator)
        print("sumS2", n, v * S0 * S0, "I", irr(n))
