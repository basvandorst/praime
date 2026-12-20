import random
from fq import *
from core import *
from f2 import compose2, lam2
K = Field(1)
irr = irreducibles(K, 5)
def toint(f): return sum(c << i for i, c in enumerate(f))
for code in range(1 << 6):
    L = [(code >> i) & 1 for i in range(6)] + [1]
    if not pderiv(L): continue
    C = Comp(K, L, irr)
    if C.a == 0: continue
    k0 = 2 * C.a + 1
    rows = []
    for k in range(k0, k0 + 2):
        sc = sa = 0
        for c2 in range(1 << k):
            F = [(c2 >> i) & 1 for i in range(k)] + [1]
            v = lam2(compose2(toint(F), toint(L)))
            sa += v
            if C.coprime(F): sc += v
        rows.append((k, sc, sa))
    if all(sc == 0 for k, sc, sa in rows) and any(sa != 0 for k, sc, sa in rows):
        print('L =', L, 'a =', C.a, 'R =', C.R, 'k, S_coprime, S_all:', rows)
        break
