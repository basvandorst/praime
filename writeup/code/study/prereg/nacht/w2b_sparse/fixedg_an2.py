import sys, math
from collections import defaultdict
from tri_lib import small_irreducibles, order_t, pmod
from pyddf import pgcd, pdiv, deriv, deg
seqs = defaultdict(dict)
for fn in sys.argv[1:]:
    for line in open(fn):
        p = list(map(int, line.split()))
        seqs[tuple(p[2:])][p[1]] = p[0]
def period(seq, start, maxP=135):
    xs = [n for n in sorted(seq) if n >= start]
    for P in range(1, maxP + 1):
        ok = True; checked = 0
        for n in xs:
            if n + P in seq:
                a, b = seq[n], seq[n + P]
                if a < 0 or b < 0: continue
                checked += 1
                if a % 2 != b % 2: ok = False; break
        if ok and checked >= 2 * P: return P
    return None
IRR = small_irreducibles(13)
def orders(h):
    out = []
    for g in IRR:
        if deg(g) > deg(h): break
        while h and pmod(h, g) == 0 and deg(h) > 0:
            out.append((deg(g), order_t(g) if g != 2 else 0)); h = pdiv(h, g)
    return out
res = {}
for g, seq in seqs.items():
    P = period(seq, 2 * g[0] + 1)
    gp = 0
    for e in g: gp ^= 1 << e
    d = deriv(gp)
    od = sorted(set(o for dd, o in orders(d))) if d else ['g\'=0']
    og = sorted(set(o for dd, o in orders(gp)))
    res[g] = P
    print(g, 'P', P, 'ord(g\' factors)', od, 'ord(g factors)', og)
