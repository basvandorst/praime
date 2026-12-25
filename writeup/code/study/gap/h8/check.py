# Independent check: (1) conic law for the (1,1,1) core via root triples (r,s,t) in F_q^3 directly;
# (2) PP identity sum 3^omega ≡ 3·PP (mod 9) at q=3, n=5 with omega from distinct-degree factorisation (gcd with t^(q^d) - t).
import itertools
from collections import Counter
def conic(q):
    # a=(t - r) etc. monic linear: abd = t^3 - e1 t^2 + e2 t - e3; class (c1, c2) = (-e1, e2)
    D = Counter()
    for r, s, t in itertools.product(range(q), repeat=3):
        D[((-(r+s+t)) % q, (r*s+r*t+s*t) % q)] += 1
    vals = Counter(D.values()); return vals
for q in (7, 11, 13, 5, 17):
    v = conic(q); print("q", q, "q mod 3", q % 3, "values:count", sorted(v.items()),
        "law:", ("q-1 x q(q-1), 2q-1 x q" if q % 3 == 1 else "q+1 x q(q-1), 1 x q"))
# (2)
q = 3; n = 5
def pmod(f, g):
    f = list(f); dg = len(g) - 1
    while len(f) - 1 >= dg and f:
        if f[-1] == 0: f.pop(); continue
        c = (f[-1] * pow(g[-1], q - 2, q)) % q; sh = len(f) - 1 - dg
        for j, y in enumerate(g): f[sh + j] = (f[sh + j] - c * y) % q
        f.pop()
    while f and f[-1] == 0: f.pop()
    return tuple(f)
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % q
    return tuple(r)
def gcd(a, b):
    while b: a, b = b, pmod(a, b)
    return a
def pquo(f, g):
    f = list(f); dg = len(g) - 1; Q = [0] * (len(f) - dg)
    for i in range(len(f) - 1, dg - 1, -1):
        c = (f[i] * pow(g[-1], q - 2, q)) % q
        if c:
            Q[i - dg] = c
            for j, y in enumerate(g): f[i - dg + j] = (f[i - dg + j] - c * y) % q
    return tuple(Q)
def omega(f):
    # distinct-degree factorisation: for d = 1.., g_d = gcd(f_rest, t^(q^d) - t); omega += deg(g_d)/d (squarefree part handled by first removing repeated factors via gcd(f, f'))
    # squarefree reduction: rad(f) computed by repeated gcd with derivative (char 3: handle p-th powers: if f' = 0, f = g(t^3) = g(t)^3 -> use g)
    def rad(f):
        if len(f) == 1: return f
        fp = tuple((i * f[i]) % q for i in range(1, len(f)))
        while fp and fp[-1] == 0: fp = fp[:-1]
        if not fp:
            g = tuple(f[i] for i in range(0, len(f), q)); return rad(g)
        g = gcd(f, fp)
        if len(g) == 1: return f
        return rad(pmul(pquo(f, g), (1,)))  # f/g then recurse: rad(f) = rad(f/g * rad(g)) ... simpler: rad(f) = rad(f/g) joined with rad(g)
    # simpler robust route: omega = number of distinct monic irreducible divisors found by scanning all monics of degree <= n/2 that are irreducible (via Gauss-free test: irreducible iff no monic divisor of degree <= deg/2)
    return None
# fallback for (2): count omega by trial division with an irreducibility test using gcd(t^(q^d) - t, g) == 1 for d < deg g
def tpow_mod(g, e):
    # t^e mod g
    r = (1,); base = (0, 1)
    while e:
        if e & 1: r = pmod(pmul(r, base), g)
        base = pmod(pmul(base, base), g); e >>= 1
    return r
def irreducible(g):
    d = len(g) - 1
    for k in range(1, d // 2 + 1):
        x = tpow_mod(g, q ** k); x = list(x) + [0] * (2 - len(x)); x[1] = (x[1] - 1) % q
        x = tuple(x); 
        while x and x[-1] == 0: x = x[:-1]
        if len(gcd(g, x)) > 1 if x else True: return False
    return True
irr = [g for d in range(1, n + 1) for g in (tuple(l) + (1,) for l in itertools.product(range(q), repeat=d)) if irreducible(g)]
def om(f):
    return sum(1 for p in irr if len(p) <= len(f) and not pmod(f, p))
fails = 0; checks = 0
for m in range(1, n + 1):
    S = Counter(); PP = Counter()
    for low in itertools.product(range(q), repeat=n):
        f = tuple(low) + (1,); w = om(f); c = tuple(f[n - i] for i in range(1, m + 1))
        S[c] += 3 ** w; PP[c] += (w == 1)
    for c in itertools.product(range(q), repeat=m):
        checks += 1; fails += (S[c] - 3 * PP[c]) % 9 != 0
print("PP identity q=3 n=5: checks", checks, "failures", fails, "irreducibles found", len(irr))
