import cmath, math, json, sys
from math import gcd, log, pi

PLIM = 10_000_000

def prime_sieve(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return s

SIEVE = prime_sieve(PLIM)
PRIMES = [i for i in range(PLIM + 1) if SIEVE[i]]

def phi(n):
    r, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            r -= r // p
        p += 1
    if m > 1:
        r -= r // m
    return r

def prime_divisors(n):
    return [p for p in range(2, n + 1) if n % p == 0 and all(p % d for d in range(2, p))]

def von_mangoldt(n):
    ps = prime_divisors(n)
    return log(ps[0]) if len(ps) == 1 else 0.0

def characters(m):
    units = [a for a in range(1, m + 1) if gcd(a, m) == 1]
    if m == 1:
        return [[1.0]]
    gens, orders = [], []
    group = {1 % m}
    elems = [1 % m]
    for g in units:
        if g % m in group:
            continue
        order = 1
        x = g % m
        while x not in group:
            x = x * g % m
            order += 1
        gens.append(g)
        orders.append(order)
        new = set()
        for e in group:
            x = e
            for _ in range(order):
                new.add(x)
                x = x * g % m
        group = new
    rep = {}
    def build(i, val, exps):
        if i == len(gens):
            rep[val] = tuple(exps)
            return
        x = val
        for e in range(orders[i]):
            build(i + 1, x, exps + [e])
            x = x * gens[i] % m
    build(0, 1 % m, [])
    chars = []
    def choose(i, js):
        if i == len(gens):
            vals = [0j] * m
            for a, exps in rep.items():
                ang = sum(2 * pi * js[k] * exps[k] / orders[k] for k in range(len(gens)))
                vals[a] = cmath.exp(1j * ang)
            chars.append(vals)
            return
        for j in range(orders[i]):
            choose(i + 1, js + [j])
    choose(0, [])
    return chars

def digamma(x):
    r = 0.0
    while x < 20:
        r -= 1 / x
        x += 1
    x2 = 1 / (x * x)
    return r + log(x) - 0.5 / x - x2 * (1 / 12 - x2 * (1 / 120 - x2 * (1 / 252 - x2 * (1 / 240 - x2 / 132))))

def L0(chi, m):
    return sum(chi[a % m] * (0.5 - a / m) for a in range(1, m + 1))

def L1(chi, m):
    return -sum(chi[a % m] * digamma(a / m) for a in range(1, m + 1)) / m

def A(q, chi, m):
    r = 1 + 0j
    for p in prime_divisors(q):
        r *= 1 - chi[p % m] / p
    for p in PRIMES:
        if q % p == 0:
            continue
        r *= 1 - (1 - chi[p % m]) ** 2 / (p - 1) ** 2
    return r

def is_principal(chi, m):
    return all(abs(chi[a] - 1) < 1e-12 for a in range(m) if gcd(a, m) == 1)

def B(q, v):
    v = v % q
    if v == 0:
        v = q
    return 0.5 - v / q

def s0c_table(q):
    f = phi(q)
    t = {}
    for v in range(q):
        if v == 0:
            t[0] = f / (2 * q) * log(q / (2 * pi)) - f / (2 * q) * sum(log(p) / (p - 1) for p in prime_divisors(q)) + 0.5
            continue
        d = gcd(v, q)
        m = q // d
        val = -f / (2 * q) * von_mangoldt(m) / phi(m) - B(q, v)
        acc = 0j
        for chi in characters(m):
            if is_principal(chi, m):
                continue
            acc += chi[(v // d) % m].conjugate() * L0(chi, m) * L1(chi, m) * A(q, chi, m)
        t[v] = val + (acc / phi(m)).real
    return t

def eps(q, a, b):
    h0 = (b - a) % q
    if h0 == 0:
        h0 = q
    cnt = sum(1 for t in range(1, h0) if gcd(t + a, q) == 1)
    return cnt - phi(q) * h0 / q

def constants(q):
    f = phi(q)
    S = s0c_table(q)
    units = [a for a in range(q) if gcd(a, q) == 1]
    c1, c2 = {}, {}
    for a in units:
        for b in units:
            c1[(a, b)] = f / 2 * (1 / f - (1 if a == b else 0))
            v = (b - a) % q
            x = -eps(q, a, b) / f + S[v] + B(q, v) - 1 / (2 * f)
            x -= sum(S[w] for w in range(q) if gcd(w + a, q) == 1) / f
            x -= sum(S[w] for w in range(q) if gcd(w - b, q) == 1) / f
            x += sum(S[(v2 - v1) % q] for v1 in units for v2 in units) / f ** 2
            c2[(a, b)] = q * x
    return c1, c2, S

def c2_triple(q, c2, a):
    f = phi(q)
    r = len(a)
    s = sum(c2[(a[i], a[i + 1])] for i in range(r - 1))
    s += f / 2 * sum((1 / j) * ((r - 1 - j) / f - sum(1 for i in range(r - j - 1) if a[i] % q == a[i + j + 1] % q)) for j in range(1, r - 1))
    return s

if __name__ == "__main__":
    out = {}
    for q in [3, 4, 5, 7, 8, 10, 12]:
        c1, c2, S = constants(q)
        out[str(q)] = {"c1": {f"{a},{b}": v for (a, b), v in c1.items()}, "c2": {f"{a},{b}": v for (a, b), v in c2.items()}, "S0c": {str(k): v for k, v in S.items()}}
        units = sorted({a for a, _ in c1})
        print(f"q={q}  sum c2 = {sum(c2.values()):.3e}  row sums:", [round(sum(c2[(a, b)] for b in units), 12) for a in units])
        for (a, b), v in sorted(c2.items()):
            print(f"  ({a},{b}) c1={c1[(a,b)]:+.4f} c2={v:+.6f}")
    json.dump(out, open(sys.argv[1], "w"), indent=1)
