import sys
from fractions import Fraction as F
from tp import *

def conditions(q, d, j):
    deg, h = hodge(q, d, j)
    vs = vertices(q, d, j)
    if not selfdual(q, d, j):
        return len(vs)
    return len(set(min(x, deg - x) for x in vs))

for fn in (sys.argv[1:] if __name__ == "__main__" else []):
    n = below = eq = vfail_mismatch = 0
    pred = 0.0
    q = d = None
    for q, d, P, j, osz, even, vals in rows(fn):
        p, r = params(q)
        deg, h = hodge(q, d, j)
        npv = newton_vals(vals)
        t = [tp_p(x, h) for x in range(deg + 1)]
        n += 1
        if any(a < b for a, b in zip(npv, t)):
            below += 1
        isq = all(a == b for a, b in zip(npv, t))
        eq += isq
        vok = all(vals[x] == tp_p(x, h) for x in vertices(q, d, j))
        vfail_mismatch += (vok != isq)
        c = conditions(q, d, j)
        pred += 1 - (1 - p ** (-osz)) ** c
    print(f"{fn.split('/')[-1]} q={q} d={d} pairs={n} below={below} NP!=TP={n-eq} ({100*(n-eq)/n:.4f}%) predicted={pred:.1f} ({100*pred/n:.4f}%) vertex-criterion mismatches={vfail_mismatch}")
