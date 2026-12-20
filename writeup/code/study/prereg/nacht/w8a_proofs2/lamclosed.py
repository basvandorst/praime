import sys
sys.dont_write_bytecode = True
from f2 import *
from lawR import phi_table
from lamfit import irreducible

def prime_factors(b):
    out = []
    p = 2
    while deg(b) > 0:
        if 2 * deg(p) > deg(b):
            out.append((b, 1))
            break
        if irreducible(p) and mod(b, p) == 0:
            e = 0
            while mod(b, p) == 0:
                b = divmod2(b, p)[0]
                e += 1
            out.append((p, e))
        p += 1
    return out

def fpow(z, e, P):
    r = 1
    while e:
        if e & 1:
            r = mulmod(r, z, P)
        z = mulmod(z, z, P)
        e >>= 1
    return r

tot = ok = 0
for c in range(2, 1 << 10):
    a, b = split_ab(c)
    if deg(b) < 1:
        continue
    fac = prime_factors(b)
    if any(e > 1 for _, e in fac):
        continue
    b_, tab = phi_table(c)
    c2 = hasse(c, 2)
    db = deriv(b)
    lams = [(P, mulmod(fpow(mod(c2, P), 3, P), inv(fpow(mod(db, P), 4, P), P), P)) for P, _ in fac]
    tot += 1
    good = True
    for r, v in tab.items():
        if v is None:
            continue
        x = mul(mul(r, r), mul(r, r)) ^ c
        s = 0
        for P, lam in lams:
            if deg(P) == 1 and False:
                pass
            s ^= trace(mulmod(lam, inv(mod(x, P), P), P), P)
        if s != v:
            good = False
            break
    ok += good
print('squarefree b, deg c <= 9: closed form lambda_P = c2(g)^3 / b\'(g)^4 matches residue formula in', ok, 'of', tot)
