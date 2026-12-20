import sys, itertools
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

def fpow(z, e, P):
    q1 = (1 << deg(P)) - 1
    e %= q1
    r = 1
    while e:
        if e & 1:
            r = mulmod(r, z, P)
        z = mulmod(z, z, P)
        e >>= 1
    return r

def main():
    cases = []
    for c in range(2, 1 << 10):
        a, b = split_ab(c)
        if deg(b) < 2 or not irreducible(b):
            continue
        P = b
        b_, tab = phi_table(c)
        goods = []
        for lam in range(1 << deg(P)):
            if all(v is None or trace(mulmod(lam, inv(mod(mul(mul(r, r), mul(r, r)) ^ c, P), P), P), P) == v for r, v in tab.items()):
                goods.append(lam)
        base = {'t': 2 % P if deg(P) > 1 else 0, 'a': mod(a, P), 'da': mod(deriv(a), P), 'db': mod(deriv(b), P),
                'h2b': mod(hasse(b, 2), P), 'h2a': mod(hasse(a, 2), P), 'h3b': mod(hasse(b, 3), P)}
        cases.append((P, goods[0], base))
    print("cases", len(cases))
    names = ['t', 'a', 'da', 'db', 'h2b', 'h2a', 'h3b']
    rng = {'t': range(0, 4), 'a': range(0, 3), 'da': range(0, 5), 'db': range(-6, 1), 'h2b': range(-2, 3), 'h2a': range(0, 3), 'h3b': range(0, 2)}
    hits = []
    for ex in itertools.product(*(rng[n] for n in names)):
        ok = True
        for P, lam, base in cases:
            v = 1
            for n, e in zip(names, ex):
                if e == 0:
                    continue
                if base[n] == 0:
                    v = None
                    break
                v = mulmod(v, fpow(base[n], e, P), P)
            if v is None or v != lam:
                ok = False
                break
        if ok:
            hits.append(ex)
    print('monomial hits', [dict(zip(names, h)) for h in hits][:10])

if __name__ == "__main__":
    main()
