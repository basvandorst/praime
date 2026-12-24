#!/usr/bin/env python3
# Referee of 9xx: Pi(3,5;4) over F_3 by direct enumeration. Polys over F_q as tuples of coeffs, low degree first.
q = 3
import itertools
def trim(a):
    a = list(a)
    while a and a[-1] == 0: a.pop()
    return tuple(a)
def deg(a): return len(a) - 1
def mul(a, b):
    if not a or not b: return ()
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % q
    return trim(r)
def mod(a, m):
    a = list(a); dm = deg(m); inv = pow(m[-1], -1, q)
    while len(a) - 1 >= dm and a:
        c = (a[-1] * inv) % q; sh = len(a) - 1 - dm
        for i, y in enumerate(m): a[sh + i] = (a[sh + i] - c * y) % q
        a = list(trim(a))
    return tuple(a)
def powmod(a, e, m):
    r = (1,); a = mod(a, m)
    while e:
        if e & 1: r = mod(mul(r, a), m)
        a = mod(mul(a, a), m); e >>= 1
    return r
def monics(d):
    for c in itertools.product(range(q), repeat=d):
        yield tuple(c) + (1,)
def is_irred(f):
    d = deg(f)
    for e in range(1, d // 2 + 1):
        for g in monics(e):
            if mod(f, g) == (): return False
    return True
irr = {d: [f for f in monics(d) if is_irred(f)] for d in range(1, 6)}
print("irreducible counts:", {d: len(v) for d, v in irr.items()}, "(expect 3,3,8,18,48)")
def factor_sqfree(f):
    # return list of irreducible factors if squarefree monic, else None
    fs = []; d = deg(f); rem = f
    for e in range(1, d + 1):
        for g in irr[e]:
            if deg(rem) >= e and mod(rem, g) == ():
                fs.append(g)
                # divide
                num = list(rem); quo = [0] * (deg(rem) - e + 1)
                for i in range(len(quo) - 1, -1, -1):
                    c = num[i + e] % q; quo[i] = c
                    for j, y in enumerate(g): num[i + j] = (num[i + j] - c * y) % q
                rem = trim(quo)
                if deg(rem) >= e and mod(rem, g) == (): return None
        if rem == (1,): break
    return fs if sum(deg(x) for x in fs) == d else None
def legendre(P, Q):
    # (P/Q), Q irreducible: P^((|Q|-1)/2) mod Q
    r = powmod(P, (q ** deg(Q) - 1) // 2, Q)
    if r == (): return 0
    return 1 if r == (1,) else -1
def jacobi(P, fs):
    s = 1
    for Q in fs:
        v = legendre(P, Q)
        if v == 0: return 0
        s *= v
    return s
H4 = [(f, factor_sqfree(f)) for f in monics(4)]
H4 = [(f, fs) for f, fs in H4 if fs is not None]
print("#H_4 =", len(H4), "(expect q^4 - q^3 = 54)")
Pi = 0
for f, fs in H4:
    S3 = sum(jacobi(P, fs) for P in irr[3]); S5 = sum(jacobi(P, fs) for P in irr[5])
    Pi += S3 * S5
pred = -(q - 1) * q**3 * (q**4 - 1) // 15
print("Pi(3,5;4) at q=3: enumerated", Pi, " predicted", pred)
from fractions import Fraction
ku = Fraction(Pi * q**4, len(H4) * len(irr[3]) * len(irr[5]))
print("kernel units", ku, "= -q^2/(q^2-1) =", Fraction(-q * q, q * q - 1))
