# Fork gapH3: F_q[t] twin of the parity shortcut. Own code, plain Python.
# Polynomials: tuples of ints mod q, low -> high, last entry nonzero (monic: == 1). Zero poly: ().
# Class of a monic f of degree n in G_m: its top m coefficients (f_{n-1}, ..., f_{n-m}), f_k = 0 for k < 0.
# G_m element = series 1 + c_1 t + ... + c_m t^m, stored as tuple (c_1..c_m); product = series product mod t^(m+1).
import itertools, math

def monics(q, d):
    for low in itertools.product(range(q), repeat=d):
        yield tuple(low) + (1,)

def deg(f): return len(f) - 1

def trim(f):
    f = list(f)
    while f and f[-1] == 0: f.pop()
    return tuple(f)

def mul(a, b, q):
    if not a or not b: return ()
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % q
    return trim(r)

def divmod_(f, a, q):
    """f = a*Q + R, a monic."""
    f = list(f); Q = [0] * max(0, len(f) - len(a) + 1); da = len(a) - 1
    for i in range(len(f) - 1, da - 1, -1):
        c = f[i] % q
        if c:
            Q[i - da] = c
            for j, y in enumerate(a): f[i - da + j] = (f[i - da + j] - c * y) % q
    return trim(Q), trim(f[:da])

def cls(f, m):
    n = deg(f)
    return tuple(f[n - i] if n - i >= 0 else 0 for i in range(1, m + 1))

def gmul(c, d, q):
    m = len(c); a = (1,) + c; b = (1,) + d; r = [0] * (m + 1)
    for i in range(m + 1):
        for j in range(m + 1 - i): r[i + j] = (r[i + j] + a[i] * b[j]) % q
    return tuple(r[1:])

def ginv(c, q):
    m = len(c); a = (1,) + c; b = [1] + [0] * m
    for i in range(1, m + 1):
        s = sum(a[j] * b[i - j] for j in range(1, i + 1)) % q
        b[i] = (-s) % q
    return tuple(b[1:])

def gpow(c, e, q):
    r = tuple([0] * len(c))
    for _ in range(e): r = gmul(r, c, q)
    return r

def irreducibles(q, N):
    """dict d -> list of monic irreducibles of degree d, d <= N (trial division by smaller irreducibles)."""
    irr = {}
    for d in range(1, N + 1):
        L = []
        for f in monics(q, d):
            ok = True
            for e in range(1, d // 2 + 1):
                for p in irr[e]:
                    if not divmod_(f, p, q)[1]: ok = False; break
                if not ok: break
            if ok: L.append(f)
        irr[d] = L
    return irr

def factor(f, q, irr):
    """exponent list of f's irreducible factors."""
    exps = []; n = deg(f)
    for d in range(1, n + 1):
        if deg(f) < 2 * d:
            break
        for p in irr[d]:
            e = 0
            while True:
                Q, R = divmod_(f, p, q)
                if R: break
                f = Q; e += 1
            if e: exps.append(e)
            if deg(f) < 2 * d: break
    if deg(f) >= 1: exps.append(1)
    return exps

def omega(f, q, irr): return len(factor(f, q, irr))
def mu(f, q, irr):
    ex = factor(f, q, irr)
    return 0 if any(e > 1 for e in ex) else (-1) ** len(ex)
def is_prime_power(f, q, irr):
    return len(factor(f, q, irr)) == 1
def is_square(f, q, irr):
    return all(e % 2 == 0 for e in factor(f, q, irr))
