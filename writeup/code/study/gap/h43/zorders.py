"""(N, PP) of the windows x^6+x^5+zeta x + c (spec C) and x^6 + zeta x^3 + x + c (spec D) over F_{2^r},
for one zeta per multiplicative order (r = 12) or all zeta (r = 6)."""
import sys, math
from lib29 import pari, weights
r = int(sys.argv[1]); allz = len(sys.argv) > 2
Q = 2**r; g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x"); one = g**0
gp = [g**i for i in range(r)]
def elem(c):
    e = 0*g; i = 0
    while c:
        if c & 1: e = e + gp[i]
        c >>= 1; i += 1
    return e
def stats(G):
    N = PP = 0
    for c in range(Q):
        fa = pari.factor(G + elem(c)); exps = [int(v) for v in fa[1]]
        wy, wz = weights(exps); N += wy - wz; PP += 1 if len(exps) == 1 else 0
    return N, PP
g = pari.ffprimroot(g)  # a primitive element
assert int(pari.fforder(g)) == Q - 1, int(pari.fforder(g))
orders = sorted(d for d in range(1, Q) if (Q - 1) % d == 0)
seen = {}
if allz:
    for zc in range(1, Q):
        z = elem(zc); o = int(pari.fforder(z))
        seen.setdefault(o, []).append((stats(x**6 + x**5 + z*x), stats(x**6 + z*x**3 + x)))
    for o in sorted(seen):
        print('r', r, 'order', o, 'n_zeta', len(seen[o]), 'distinct (C,D):', sorted(set(seen[o])))
else:
    for o in orders:
        z = g**((Q - 1)//o)
        print('r', r, 'order', o, 'C:', stats(x**6 + x**5 + z*x), 'D:', stats(x**6 + z*x**3 + x), flush=True)
