import cmath
import math
import sys

EULER = 0.5772156649015329
BERN = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6]


def factor(n):
    f = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def prime_power_chars(p, e):
    q = p ** e
    if p == 2:
        if e == 1:
            return [{1: 1}]
        if e == 2:
            return [{1: 1, 3: 1}, {1: 1, 3: -1}]
        order = q // 4
        logs = {}
        v = 1
        for k in range(order):
            logs[v] = (0, k)
            logs[(q - v) % q] = (1, k)
            v = v * 5 % q
        out = []
        for s in (0, 1):
            for j in range(order):
                out.append({r: (-1) ** (s * a) * cmath.exp(2j * math.pi * j * k / order) for r, (a, k) in logs.items()})
        return out
    phi = q - q // p
    g = 2
    while True:
        v, ok = 1, True
        for k in range(1, phi):
            v = v * g % q
            if v == 1:
                ok = False
                break
        if ok:
            break
        g += 1
    logs = {}
    v = 1
    for k in range(phi):
        logs[v] = k
        v = v * g % q
    return [{r: cmath.exp(2j * math.pi * j * k / phi) for r, k in logs.items()} for j in range(phi)]


def characters(q):
    f = factor(q)
    tables = [{0: 1}] if q == 1 else None
    mods = []
    for p, e in f.items():
        mods.append((p ** e, prime_power_chars(p, e)))
    chars = [[1.0 + 0j] * q]
    cur_mod = 1
    for m, pcs in mods:
        new = []
        for c in chars:
            for pc in pcs:
                row = [0j] * q
                for n in range(q):
                    if math.gcd(n, q) != 1:
                        continue
                    row[n] = c[n] * pc[n % m]
                new.append(row)
        chars = new
    for row in chars:
        for n in range(q):
            if math.gcd(n, q) != 1:
                row[n] = 0j
    return chars


def is_primitive(row, q):
    for p in factor(q):
        qq = q // p
        for n in range(1, q):
            if math.gcd(n, q) == 1 and n % qq == 1 % qq and abs(row[n] - 1) > 1e-9:
                break
        else:
            return False
    return True


def conductor(row, q):
    for qq in sorted(d for d in range(1, q + 1) if q % d == 0):
        ok = True
        for n in range(1, q):
            if math.gcd(n, q) == 1 and n % qq == 1 % qq and abs(row[n] - 1) > 1e-9:
                ok = False
                break
        if ok:
            return qq
    return q


def deriv_terms(k, order):
    terms = {(k, 1): 1.0}
    out = [dict(terms)]
    for _ in range(order):
        nt = {}
        for (j, n), c in terms.items():
            if j > 0:
                nt[(j - 1, n + 1)] = nt.get((j - 1, n + 1), 0.0) + c * j
            nt[(j, n + 1)] = nt.get((j, n + 1), 0.0) - c * n
        terms = nt
        out.append(dict(terms))
    return out


def eval_terms(terms, t):
    lt = math.log(t)
    return sum(c * lt ** j / t ** n for (j, n), c in terms.items())


def lderiv_at_1(row, q, k, M=400):
    ders = deriv_terms(k, 2 * len(BERN))
    total = 0j
    for a in range(1, q + 1):
        c = row[a % q]
        if c == 0:
            continue
        s = 0.0
        for m in range(M):
            n = m * q + a
            s += math.log(n) ** k / n
        T = M * q + a
        s += -math.log(T) ** (k + 1) / ((k + 1) * q)
        s += eval_terms(ders[0], T) / 2
        for i, b in enumerate(BERN):
            r = 2 * i + 1
            s -= b / math.factorial(2 * i + 2) * q ** r * eval_terms(ders[r], T)
        total += c * s
    return (-1) ** k * total


def digamma(x):
    r = 0.0
    while x < 20:
        r -= 1 / x
        x += 1
    x2 = 1 / (x * x)
    return r + math.log(x) - 0.5 / x - x2 * (1 / 12 - x2 * (1 / 120 - x2 * (1 / 252 - x2 * (1 / 240 - x2 / 132))))


def primitive_data(qmax):
    out = []
    for q in range(3, qmax + 1):
        for idx, row in enumerate(characters(q)):
            if not is_primitive(row, q):
                continue
            a = 0 if abs(row[q - 1] - 1) < 1e-9 else 1
            real = all(abs(v.imag) < 1e-9 for v in row)
            L0 = lderiv_at_1(row, q, 0)
            L1 = lderiv_at_1(row, q, 1)
            L2 = lderiv_at_1(row, q, 2)
            r1 = L1 / L0
            r2 = L2 / L0 - r1 * r1
            g0 = digamma((1 + a) / 2)
            g1 = math.pi ** 2 / 2 if a == 0 else math.pi ** 2 / 6
            S = math.log(q / math.pi) + g0 + 2 * r1.real
            dxi = 0.25 * g1 + r2
            W = 2 * S - 2 * dxi.real
            out.append(dict(q=q, idx=idx, parity=a, real=real, L1=L0, dL1=L1, ddL1=L2, S=S, W=W, r1=r1.real, row=row))
    return out


def validate():
    row4 = characters(4)
    chi4 = [r for r in row4 if is_primitive(r, 4)][0]
    L0 = lderiv_at_1(chi4, 4, 0)
    L1 = lderiv_at_1(chi4, 4, 1)
    ref1 = math.pi / 4 * (EULER + 2 * math.log(2) + 3 * math.log(math.pi) - 4 * math.lgamma(0.25))
    print("chi4 L(1)", L0.real, "pi/4", math.pi / 4, "diff", abs(L0 - math.pi / 4))
    print("chi4 L'(1)", L1.real, "ref", ref1, "diff", abs(L1 - ref1))
    worst = 0.0
    for q in range(3, 61):
        for row in characters(q):
            if not is_primitive(row, q):
                continue
            L0 = lderiv_at_1(row, q, 0)
            ref = -sum(row[a] * digamma(a / q) for a in range(1, q)) / q
            worst = max(worst, abs(L0 - ref))
            for k in (1, 2):
                v1 = lderiv_at_1(row, q, k, 200)
                v2 = lderiv_at_1(row, q, k, 800)
                worst = max(worst, abs(v1 - v2))
    print("worst |L(1) - digamma formula| and M=200 vs 800 for L', L'':", worst)
    row3 = [r for r in characters(3) if is_primitive(r, 3)][0]
    print("chi3 L(1)", lderiv_at_1(row3, 3, 0).real, "ref", math.pi / (3 * math.sqrt(3)))


if __name__ == "__main__":
    validate()
