import random
MUL = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
INV = [0,1,3,2]
def trim(a):
    while a and a[-1] == 0: a.pop()
    return a
def add(a, b):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) ^ (b[i] if i < len(b) else 0) for i in range(n)])
def mul(a, b):
    if not a or not b: return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] ^= MUL[x][y]
    return trim(r)
def divmod_(a, b):
    a = a[:]; q = [0] * max(0, len(a) - len(b) + 1); il = INV[b[-1]]
    while len(a) >= len(b) and a:
        c = MUL[a[-1]][il]; s = len(a) - len(b); q[s] = c
        for j, y in enumerate(b): a[s + j] ^= MUL[c][y]
        trim(a)
    return trim(q), a
def mod(a, b): return divmod_(a, b)[1]
def gcd(a, b):
    while b: a, b = b, mod(a, b)
    return a
def deriv(a): return trim([a[i] if i % 2 else 0 for i in range(1, len(a))])
def powmod_frob(x, G, times):
    for _ in range(times):
        x2 = x
        for _ in range(2): x2 = mod(mul(x2, x2), G)
        x = x2
    return x
def omega(G):
    if len(gcd(G, deriv(G))) > 1: return None
    n = 0; H = G; x = [0, 1]; i = 0
    while len(H) > 1:
        if 2 * (i + 1) > len(H) - 1:
            n += 1; break
        i += 1
        x = powmod_frob(mod(x, H), H, 1)
        h = gcd(H, add(x, [0, 1]))
        if len(h) > 1:
            n += (len(h) - 1) // i
            H = divmod_(H, h)[0]
    return n
def lam(G):
    w = omega(G)
    return None if w is None else (-1) ** w
def compose(F, L):
    r = []
    for c in reversed(F): r = add(mul(r, L), [c] if c else [])
    return r
import itertools
for n in (2, 3, 4):
    c = sum(1 for t in itertools.product(range(4), repeat=n) if omega(list(t) + [1]) == 1)
    print("irreducible monic over F4 of degree", n, ":", c)
random.seed(7)
tot = bad = skip = 0
for d in (6, 8):
    for _ in range(8):
        L = [random.randrange(4) for _ in range(d + 1)]
        L[d] = random.randrange(1, 4); L[1] = random.randrange(1, 4)
        for i in range(3, d, 2): L[i] = 0
        lL = lam(L)
        for _ in range(25):
            k = random.randint(1, 4)
            F = [random.randrange(4) for _ in range(k)] + [1]
            s = F[k - 1]
            l = lam(compose(F, L))
            if l is None: skip += 1; continue
            pred = lL ** (k + 1) * lam(add(L, [s]) if s else L)
            tot += 1; bad += l != pred
print("GL_4 independent check: cases", tot, "mismatches", bad, "skipped", skip)
