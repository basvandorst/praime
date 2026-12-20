import sys
sys.dont_write_bytecode = True
from f2 import *
from lawR import phi_table

def irreducible(f):
    d = deg(f)
    x = 2
    for _ in range(d // 2):
        x = mulmod(x, x, f)
        if gcd(x ^ 2, f) != 1:
            return False
    return d >= 1

checked = fit = unique = 0
for c in range(2, 1 << 10):
    a, b = split_ab(c)
    if deg(b) < 2 or not irreducible(b):
        continue
    b_, tab = phi_table(c)
    checked += 1
    good = []
    for lam in range(1 << deg(b)):
        ok = True
        for r, v in tab.items():
            if v is None:
                continue
            x = mod(mul(mul(r, r), mul(r, r)) ^ c, b)
            if trace(mulmod(lam, inv(x, b), b), b) != v:
                ok = False
                break
        if ok:
            good.append(lam)
    fit += bool(good)
    unique += len(good) == 1
print('c with irreducible b, deg b >= 2, deg c <= 9:', checked, 'additive-character fit (sigma = +1):', fit, 'unique:', unique)
