import sys
sys.dont_write_bytecode = True
from f2 import *
from lawR import phi_table
from lam import irreducible

def taylor(g, P, n):
    return [mod(hasse(g, i), P) for i in range(n)]

def smul(u, v, P, n):
    w = [0] * n
    for i in range(n):
        if u[i]:
            for j in range(n - i):
                w[i + j] ^= mulmod(u[i], v[j], P)
    return w

def sinv(u, P, n):
    w = [0] * n
    i0 = inv(u[0], P)
    w[0] = i0
    for k in range(1, n):
        acc = 0
        for j in range(1, k + 1):
            acc ^= mulmod(u[j], w[k - j], P)
        w[k] = mulmod(acc, i0, P)
    return w

def fsqrt(z, P):
    for _ in range(deg(P) - 1):
        z = mulmod(z, z, P)
    return z

ok = tot = 0
for c in range(2, 1 << 10):
    a, b = split_ab(c)
    if deg(b) < 2 or not irreducible(b):
        continue
    P = b
    tot += 1
    c2, c3 = hasse(c, 2), hasse(c, 3)
    N = mul(8, mul(c2, mul(c2, c2) ^ mul(mul(b, b), c3)))
    Nt = taylor(N, P, 4)
    bt = taylor(b, P, 5)[1:]
    ib = sinv(bt, P, 4)
    ib4 = smul(smul(ib, ib, P, 4), smul(ib, ib, P, 4), P, 4)
    U = smul(Nt, ib4, P, 4)[3]
    dc = taylor(c, P, 4)
    dc[0] = 0
    V = smul(smul(Nt, dc, P, 4), ib4, P, 4)[3]
    lam = U ^ fsqrt(V, P)
    b_, tab = phi_table(c)
    good = all(v is None or trace(mulmod(lam, inv(mod(mul(mul(r, r), mul(r, r)) ^ c, P), P), P), P) == v for r, v in tab.items())
    ok += good
print('explicit lambda_P = U + sqrt(V): irreducible b, deg b >= 2, deg c <= 9:', ok, 'of', tot)
