import cmath
import math
from itertools import product

PI = math.pi
EULER = 0.5772156649015329
BERN = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6]


def digamma(z):
    acc = 0
    while z.real < 12:
        acc -= 1 / z
        z += 1
    r = (cmath.log(z) if isinstance(z, complex) else math.log(z)) - 1 / (2 * z)
    for j, b in enumerate(BERN[:6], start=1):
        r -= b / (2 * j) / z ** (2 * j)
    return r + acc


def poch(s, m):
    p = 1.0
    for i in range(m):
        p *= s + i
    return p


def dpoch(s, m):
    tot = 0.0
    for i in range(m):
        p = 1.0
        for k in range(m):
            p *= 1.0 if k == i else s + k
        tot += p
    return tot


def hurwitz_parts(s, x, N=30):
    y = N + x
    ly = math.log(y)
    v = sum((n + x) ** -s for n in range(N))
    dv = -sum(math.log(n + x) * (n + x) ** -s for n in range(N))
    if s == 1:
        v += -ly
        dv += ly * ly / 2
    else:
        v += y ** (1 - s) / (s - 1)
        dv += -ly * y ** (1 - s) / (s - 1) - y ** (1 - s) / (s - 1) ** 2
    v += y ** -s / 2
    dv += -ly * y ** -s / 2
    for j, b in enumerate(BERN, start=1):
        c = b / math.factorial(2 * j)
        m = 2 * j - 1
        e = y ** (-s - 2 * j + 1)
        v += c * poch(s, m) * e
        dv += c * (dpoch(s, m) - poch(s, m) * ly) * e
    return v, dv


def discrete_log(p):
    for g in range(2, p):
        if len({pow(g, k, p) for k in range(p - 1)}) == p - 1:
            break
    return {pow(g, k, p): k for k in range(p - 1)}


ODD_PRIMES = [3, 5, 7, 11]
DLOG = {p: discrete_log(p) for p in ODD_PRIMES}
LAM = []
for n in range(2, 4000):
    m, p = n, None
    for d in range(2, n + 1):
        if m % d == 0:
            p = d
            break
    while m % p == 0:
        m //= p
    if m == 1:
        LAM.append((n, math.log(p)))


def char_value(ks, primes, n):
    z = 1
    for p, k in zip(primes, ks):
        r = n % p
        if r == 0:
            return 0
        z *= cmath.exp(2j * PI * k * DLOG[p][r] / (p - 1))
    return z


def lprime_over_l(chi, q, s):
    F = dF = 0
    for a in range(1, q):
        c = chi(a)
        if c == 0:
            continue
        v, dv = hurwitz_parts(s, a / q)
        F += c * v
        dF += c * dv
    return -math.log(q) + dF / F


def lprime_over_l_euler(chi, s):
    return -sum(l * chi(n) * n ** -s for n, l in LAM)


SMOOTH = {}


def smooth_T(q, a):
    if (q, a) in SMOOTH:
        return SMOOTH[(q, a)]
    h, tot, t = 0.01, 0.0, -12.0
    while t <= 12.0:
        tot += h / math.cosh(PI * t) * digamma(complex((0.5 + a) / 2, t / 2)).real
        t += h
    SMOOTH[(q, a)] = 0.5 * math.log(q / PI) + 0.5 * tot
    return SMOOTH[(q, a)]


def char_sums(primes, ks):
    q = math.prod(primes)
    chi = lambda n: char_value(ks, primes, n)
    a = 0 if (chi(q - 1).real > 0) else 1
    lp1 = lprime_over_l(chi, q, 1).real
    lp2 = lprime_over_l(chi, q, 2).real
    R1 = 0.5 * math.log(q / PI) + 0.5 * digamma((1 + a) / 2) + lp1
    R2 = 0.5 * math.log(q / PI) + 0.5 * digamma((2 + a) / 2) + lp2
    T = smooth_T(q, a) + 2 * (lp1 - lp2)
    vals = [(n, l, chi(n).real) for n, l in LAM]
    for k in range(2, 60):
        T -= 2 * (-1) ** k * sum(l * c * n ** -(1 + k) for n, l, c in vals)
    SI = 4 * R1 - T if a == 0 else 2 * R2 - 2 * R1 + T
    return q, a, 4 * R1, SI


def zeta_SI():
    g = [float(l) for l in open('/home/bas/tien-experimenten/nacht/x15_denoise/dl/zeros1')]
    main = 2 * (2 + EULER - math.log(4 * PI))
    corr = 2 * sum(-PI / math.cosh(PI * t) for t in g[:50])
    return main, main + corr


def main():
    zmain, zSI = zeta_SI()
    per_cond = {}
    for r in range(0, 5):
        from itertools import combinations
        for sub in combinations(ODD_PRIMES, r):
            if r == 0:
                per_cond[()] = [(1, 0, zmain, zSI)]
                continue
            rows = []
            for ks in product(*[range(1, p - 1) for p in sub]):
                rows.append(char_sums(list(sub), ks))
            per_cond[sub] = rows
    import json
    out = {}
    for sub, rows in per_cond.items():
        out['x'.join(map(str, sub)) or '1'] = {
            'n': len(rows),
            'S2_sum': sum(r[2] for r in rows),
            'SI_sum': sum(r[3] for r in rows),
            'SI_even': sum(r[3] for r in rows if r[1] == 0),
            'SI_odd': sum(r[3] for r in rows if r[1] == 1),
        }
    json.dump(out, open('/home/bas/tien-experimenten/nacht/x28_Ktheory/charsums.json', 'w'), indent=1)
    for k, v in out.items():
        print(k, v)


if __name__ == '__main__':
    main()
