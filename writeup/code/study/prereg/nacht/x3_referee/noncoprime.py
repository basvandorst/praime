import random
from fq import *
from core import *
from f2 import compose2, lam2
K = Field(1)
irr = irreducibles(K, 6)
rng = random.Random(1213)
def toint(f): return sum(c << i for i, c in enumerate(f))
nL = incons = 0
ex = None
while nL < 40:
    d = rng.randint(4, 9)
    L = rand_poly(K, rng, d)
    if not pderiv(L): continue
    C = Comp(K, L, irr)
    if C.a == 0: continue
    nL += 1
    R2 = pmul(K, C.R, C.R)
    groups = {}
    for k in range(2 * C.a + 1, 2 * C.a + 4):
        for _ in range(150):
            F = rand_poly(K, rng, k)
            if C.coprime(F): continue
            key = (k % 2, F[k - 1], tuple(pmod(K, F, R2)))
            e = lam2(compose2(toint(F), toint(L))) * (lam2(toint(F)) if d % 2 else 1)
            groups.setdefault(key, set()).add(e)
    bad = [k for k, v in groups.items() if len(v) > 1]
    if bad:
        incons += 1
        if ex is None: ex = (L, C.R, bad[0])
print('non-coprime F: L with eps not a function of (deg mod 2, s, F mod R^2):', incons, '/', nL, 'example', ex)
