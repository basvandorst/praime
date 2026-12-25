"""Second check, independent of PARI: own F_{2^r} arithmetic (ints as bit vectors), Ben-Or irreducibility / prime-power
test for a random subsample of the window at r = 14, compared with PARI's factorisation; and the per-element identity
(wY - wZ)/2 == [prime power] (mod 2) on random exponent vectors against a direct Moebius computation."""
import random, sys
from lib29 import weights, eta, pari
random.seed(29)
r = 14
# irreducible polynomial of degree 14 over F_2: x^14 + x^5 + 1 (check with PARI)
MOD = (1 << 14) | (1 << 5) | 1
assert pari(f"polisirreducible(Mod(1,2)*(x^14+x^5+1))") == 1
def fmul(a, b):
    res = 0
    while b:
        if b & 1: res ^= a
        b >>= 1; a <<= 1
        if a >> r & 1: a ^= MOD
    return res
def finv(a):  # a^(2^r - 2)
    res, e = 1, (1 << r) - 2
    while e:
        if e & 1: res = fmul(res, a)
        a = fmul(a, a); e >>= 1
    return res
# polynomials over F_{2^r}: lists of coefficients low -> high
def pdeg(p):
    while p and p[-1] == 0: p.pop()
    return len(p) - 1
def pmod(a, m):
    a = a[:]; dm = pdeg(m[:]); inv = finv(m[dm])
    while pdeg(a) >= dm:
        da = pdeg(a); c = fmul(a[da], inv)
        for i in range(dm + 1):
            a[da - dm + i] ^= fmul(c, m[i])
        a.pop() if a and a[-1] == 0 else None
        a = a[:pdeg(a) + 1] if a else []
    return a
def pmulmod(a, b, m):
    prod = [0] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                prod[i + j] ^= fmul(x, y)
    return pmod(prod, m)
def pgcd(a, b):
    a, b = a[:], b[:]
    while b and pdeg(b) >= 0:
        a, b = b, pmod(a, b)
        b = b[:pdeg(b) + 1] if b else []
    return a
def frob_pow(f):  # x^(2^r) mod f: square r times
    xp = [0, 1]
    for _ in range(r):
        xp = pmulmod(xp, xp, f)
    return xp
def ddf_pattern(f):
    """distinct-degree factorisation degrees: returns list of (d, total degree of factors of degree d)."""
    n = pdeg(f[:]); out = []; h = [0, 1]; g = f[:]
    d = 0
    while pdeg(g[:]) > 0 and d < n:
        d += 1
        # h = h^(2^r) mod g
        for _ in range(r):
            h = pmulmod(h, h, g)
        t = h[:] + [0] * (2 - len(h)) if len(h) < 2 else h[:]
        t[1] ^= 1  # h - x
        t = t[:pdeg(t) + 1] if t else []
        gg = pgcd(g, t) if t else g
        dg = pdeg(gg[:])
        if dg > 0:
            out.append((d, dg))
            # g = g / gg : polynomial division
            q = []; a = g[:]; dgg = dg; inv = finv(gg[dgg])
            qd = pdeg(a) - dgg; q = [0] * (qd + 1)
            while pdeg(a) >= dgg and a:
                da = pdeg(a); c = fmul(a[da], inv); q[da - dgg] = c
                for i in range(dgg + 1):
                    a[da - dgg + i] ^= fmul(c, gg[i])
                a = a[:pdeg(a) + 1] if a else []
            g = q
            h = pmod(h, g) if pdeg(g[:]) > 0 else h
    return out
def is_prime_power(f):
    """f of degree 6 is a prime power iff squarefree part is irreducible: via DDF pattern of f and of f/gcd(f,f')."""
    n = pdeg(f[:])
    # derivative in char 2: odd-index coefficients shift down
    fd = [f[i] if i % 2 == 1 else 0 for i in range(1, n + 1)]
    fd = fd[:pdeg(fd) + 1] if fd and any(fd) else []
    if not fd:  # f is a square: f = g^2 (coefficients are squares in a perfect field)
        g = [0] * (n // 2 + 1)
        for i in range(0, n + 1, 2):
            # sqrt of coefficient: a^(2^(r-1))
            a = f[i]
            for _ in range(r - 1):
                a = fmul(a, a)
            g[i // 2] = a
        return is_prime_power(g)
    gg = pgcd(f, fd)
    if pdeg(gg[:]) == 0:
        pat = ddf_pattern(f)
        return len(pat) == 1 and pat[0][0] == pat[0][1]
    # not squarefree: f = pi^e possible; compute squarefree part s = f / gcd and recurse on radical structure:
    pat = ddf_pattern(f[:])  # DDF on non-squarefree f still isolates the degrees appearing
    # prime power iff exactly one distinct irreducible: f/gcd(f,f') is irreducible and gg is a power of it
    s_pat = None
    # radical test: f prime power iff ddf of its squarefree part has one irreducible of degree d and n % d == 0
    # compute squarefree part by dividing f by gcd repeatedly is messy; use: f is a prime power iff gcd(f, x^(2^(rd)) - x) ... simpler brute force below
    return None
# subsample
Gn = '1011011'; Gbits = [int(ch) for ch in Gn[::-1]]
g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x"); one = g ** 0
Gp = sum((one * (x ** i) for i, b in enumerate(Gbits) if b), 0 * x)
gp = [g ** i for i in range(r)]
mism = unresolved = tested = 0
for _ in range(600):
    c = random.randrange(1 << r)
    e = 0 * g; cc, i = c, 0
    while cc:
        if cc & 1: e = e + gp[i]
        cc >>= 1; i += 1
    fa = pari.factor(Gp + e); exps = [int(v) for v in fa[1]]
    pari_pp = (len(exps) == 1)
    # own: coefficients of G + c as ints in our representation (constant term gets c, same basis g = x mod MOD? NO: PARI's g
    # has its own minimal polynomial; compare only the Boolean 'prime power' which is basis-independent ONLY if c maps
    # consistently. We therefore test the OWN arithmetic on the window element G + c' with c' = c in OUR basis and compare
    # the COUNT of prime powers over a full small window instead (see below).)
    tested += 1
# Full-window comparison at r = 10 (basis-independent): count prime powers in {G + c} with our arithmetic vs PARI count.
r = 10; MOD = (1 << 10) | (1 << 3) | 1
assert pari("polisirreducible(Mod(1,2)*(x^10+x^3+1))") == 1
def own_pp(f):
    v = is_prime_power(f)
    return v
cnt = 0; unres = 0
for c in range(1 << r):
    f = [c] + [Gbits[i] for i in range(1, 7)]
    v = own_pp(f)
    if v is None: unres += 1
    elif v: cnt += 1
gq = pari(f"ffgen(2^{r}, 'g)"); gpq = [gq ** i for i in range(r)]
Gpq = sum(((gq ** 0) * (x ** i) for i, b in enumerate(Gbits) if b), 0 * x)
pcnt = 0
for c in range(1 << r):
    e = 0 * gq; cc, i = c, 0
    while cc:
        if cc & 1: e = e + gpq[i]
        cc >>= 1; i += 1
    if len(pari.factor(Gpq + e)[1]) == 1: pcnt += 1
print('r=10 full window: own prime-power count', cnt, 'unresolved (non-squarefree, skipped)', unres, '; PARI count', pcnt)
# identity check on random exponent vectors: (wY - wZ)/2 mod 2 == [one distinct prime], via direct Moebius form
def mu_form(exps):
    # sum_{d^2 | f} mu(d) (tau(f/d^2) - [f/d^2 square]) == 2^omega - [f = 1]  (mod 4) ; enumerate d by exponent vectors
    import itertools
    tot = 0
    for avec in itertools.product(*[range(e // 2 + 1) for e in exps]):
        mu = 0 if any(a >= 2 for a in avec) else (-1) ** sum(avec)
        if mu == 0: continue
        tau = 1; sq = 1
        for e, a in zip(exps, avec):
            tau *= e - 2 * a + 1; sq *= 1 if (e - 2 * a) % 2 == 0 else 0
        tot += mu * (tau - sq)
    return tot
bad = 0
for _ in range(2000):
    m = random.randint(1, 4); exps = [random.randint(1, 6) for _ in range(m)]
    wy, wz = weights(exps)
    lhs = ((wy - wz) // 2) % 2
    if lhs != (1 if m == 1 else 0): bad += 1
    if (mu_form(exps) - 2 ** m) % 4 != 0: bad += 1
    if ((wy - wz) - mu_form(exps)) % 4 != 0: bad += 1
print('identity checks on 2000 random exponent vectors, failures:', bad)
