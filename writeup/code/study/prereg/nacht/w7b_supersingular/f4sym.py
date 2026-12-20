import sys, itertools
sys.dont_write_bytecode = True
from eng import mulmod, powmod, irreducible, deg
def f4_stab(P):
    d = deg(P)
    q = (1 << d) - 1
    g = None
    for a in range(2, 1 << d):
        if powmod(a, q // 3, P) != 1 and all(powmod(a, q // p, P) != 1 for p in (3,)):
            pass
    w = None
    for a in range(2, 1 << d):
        x = powmod(a, q // 3, P)
        if x != 1:
            w = x
            break
    F4 = [0, 1, w, mulmod(w, w, P)]
    th = 2
    conj = [powmod(th, 1 << i, P) for i in range(d)]
    S0 = frozenset(conj[0::2])
    S1 = frozenset(conj[1::2])
    def inv(x):
        return powmod(x, q - 1, P)
    out = []
    for a, b, c, e in itertools.product(F4, repeat=4):
        det = mulmod(a, e, P) ^ mulmod(b, c, P)
        if det == 0:
            continue
        img = set()
        ok = True
        for x in S0:
            den = mulmod(c, x, P) ^ e
            if den == 0:
                ok = False
                break
            img.add(mulmod(mulmod(a, x, P) ^ b, inv(den), P))
        if not ok:
            continue
        img = frozenset(img)
        if img == S0:
            out.append(('fix', a, b, c, e))
        elif img == S1:
            out.append(('swap', a, b, c, e))
    return out
if __name__ == '__main__':
    import json
    from collections import defaultdict
    for f in sys.argv[1:]:
        by = defaultdict(bool)
        for l in open(f):
            r = json.loads(l)
            if r['n'] == 3:
                by[r['M']] |= len(r['torsion_pairs']) > 0
        for M in sorted(by):
            st = f4_stab(M)
            nfix = sum(1 for s in st if s[0] == 'fix')
            nswap = sum(1 for s in st if s[0] == 'swap')
            print(M, deg(M), 'order3 pairs', by[M], 'fix', nfix, 'swap', nswap)
