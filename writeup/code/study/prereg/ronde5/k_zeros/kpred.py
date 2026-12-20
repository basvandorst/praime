import sys
from decimal import Decimal as Dc, getcontext

getcontext().prec = 90


def mobius(n):
    r, d = 1, 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            if n % d == 0:
                return 0
            r = -r
        d += 1
    return -r if n > 1 else r


def irr(e):
    return sum(mobius(k) * 2 ** (e // k) for k in range(1, e + 1) if e % k == 0) // e


def deg(a):
    return a.bit_length() - 1


def pmod(a, p):
    dp = deg(p)
    while a and deg(a) >= dp:
        a ^= p << (deg(a) - dp)
    return a


def pdiv(a, p):
    q, dp = 0, deg(p)
    while a and deg(a) >= dp:
        s = deg(a) - dp
        q |= 1 << s
        a ^= p << s
    return q


def log1p(x):
    s, t, k = Dc(0), x, 1
    while abs(t) > Dc(10) ** -95:
        s += t / k
        k += 1
        t = -t * x
    return s


S0 = 4 * sum(irr(e) * log1p(-Dc(1) / Dc((2 ** e - 1) ** 2)) for e in range(2, 320)).exp()


def series_mul_binom(s, I, w, e, K):
    out = s[:]
    c = Dc(1)
    for j in range(1, K // e + 1):
        if j > I:
            break
        c = c * (I - j + 1) / j * w
        for k in range(K, e * j - 1, -1):
            out[k] += c * s[k - e * j]
    return out


def build(K):
    W = [Dc(0)] * (K + 1)
    W[0] = Dc(1)
    X = W[:]
    for e in range(2, K + 1):
        q = 2 ** e
        W = series_mul_binom(W, irr(e), Dc(1) / (q - 2), e, K)
        X = series_mul_binom(X, irr(e), Dc(2 * q - 3) / Dc((q - 2) ** 2), e, K)
    return W, X


def divide_factor(W, w, e, K):
    out = W[:]
    for k in range(e, K + 1):
        out[k] -= w * out[k - e]
    return out


primes = [f for e in range(2, 13) for f in range(2 ** e, 2 ** (e + 1)) if f % 2 == 1 and bin(f).count("1") % 2 == 1]
irrs = []
for f in primes:
    if all(pmod(f, p) for p in irrs if 2 * deg(p) <= deg(f)):
        irrs.append(f)


def factor(d):
    out = []
    for p in irrs:
        if deg(p) > deg(d):
            break
        if pmod(d, p) == 0:
            out.append(deg(p))
            d = pdiv(d, p)
    return out


def main(vfile, nmin, nmax):
    K = nmax
    W, X = build(K)
    mods = []
    for line in open(vfile):
        f = line.split()
        d = int(f[0])
        es = factor(d) if d > 1 else []
        mods.append((d, es, [Dc(x) for x in f[3:]]))
    pre = []
    for d, es, Vz in mods:
        wd, phi, prodw = Dc(1), 1, Dc(1)
        Wd = W[:]
        for e in es:
            wp = Dc(1) / (2 ** e - 2)
            wd *= wp
            phi *= 2 ** e - 1
            prodw *= 1 + wp
            Wd = divide_factor(Wd, wp, e, K)
        pre.append((d, sum(es), wd, phi, prodw, Wd, Vz))
    for n in range(nmin, nmax + 1):
        m = n - 2
        I = irr(n)
        base = Dc(I * I) / Dc(2 ** n)
        sumS2 = S0 * S0 * sum(X[k] * (2 ** (m - k) - 1) for k in range(m))
        c = Dc(2 ** (2 * n)) * S0 / (Dc(I * I) * sumS2)
        perdeg = [Dc(0)] * 13
        for d, D, wd, phi, prodw, Wd, Vz in pre:
            if D > n - 3:
                continue
            BS = S0 * prodw * sum(Wd[k] * (2 ** (m - D - k) - 1) for k in range(m - D))
            VHL = base * BS + I - Dc(I * I) / phi
            perdeg[D] += c * wd * (Vz[n - nmin] - VHL)
        print(n, "%.10f" % float(sum(perdeg)), " ".join("%.6f" % float(x) for x in perdeg))
        sys.stdout.flush()


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
