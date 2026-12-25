# Fork gapH8: F_q[t] mod-3 twin. Own plain-Python code.
# Polynomials: tuples low->high, monic (last == 1). Class in G_m: top m coefficients (f_{n-1}..f_{n-m}), zero-padded.
import itertools
from collections import Counter, defaultdict

def monics(q, d):
    for low in itertools.product(range(q), repeat=d):
        yield tuple(low) + (1,)

def deg(f): return len(f) - 1

def mul(a, b, q):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % q
    return tuple(r)

def cls(f, m):
    n = deg(f)
    return tuple(f[n - i] if n - i >= 0 else 0 for i in range(1, m + 1))

def divides(a, f, q):
    f = list(f); da = len(a) - 1
    for i in range(len(f) - 1, da - 1, -1):
        c = f[i] % q
        if c:
            for j, y in enumerate(a):
                f[i - da + j] = (f[i - da + j] - c * y) % q
    return not any(f[:da])

def irreducibles(q, N):
    irr = {}
    for d in range(1, N + 1):
        L = []
        for f in monics(q, d):
            ok = True
            for e in range(1, d // 2 + 1):
                if any(divides(p, f, q) for p in irr[e]):
                    ok = False; break
            if ok: L.append(f)
        irr[d] = L
    return irr

def omega(f, q, irr):
    """number of distinct irreducible factors, and whether f is a prime power."""
    n = deg(f); w = 0; rest = f
    for d in range(1, n + 1):
        if deg(rest) < d: break
        for p in irr[d]:
            if divides(p, rest, q):
                w += 1
                while divides(p, rest, q):
                    rest = quo(rest, p, q)
    return w

def quo(f, a, q):
    f = list(f); da = len(a) - 1; Q = [0] * (len(f) - da)
    for i in range(len(f) - 1, da - 1, -1):
        c = f[i] % q
        if c:
            Q[i - da] = c
            for j, y in enumerate(a):
                f[i - da + j] = (f[i - da + j] - c * y) % q
    return tuple(Q)

def triple_counts(q, n, m, degsets=None):
    """D(c) = #{(a,b,d) monic, deg a+deg b+deg d = n, (restricted degree triples), abd in class c}."""
    D = Counter()
    for ja in range(0, n + 1):
        for jb in range(0, n + 1 - ja):
            jd = n - ja - jb
            if degsets is not None and (ja, jb, jd) not in degsets: continue
            prods = Counter()
            A = list(monics(q, ja)); B = list(monics(q, jb))
            AB = Counter(mul(a, b, q) for a in A for b in B)
            for dd in monics(q, jd):
                for ab, cnt in AB.items():
                    D[cls(mul(ab, dd, q), m)] += cnt
    return D

def all_classes(q, m):
    return list(itertools.product(range(q), repeat=m))
