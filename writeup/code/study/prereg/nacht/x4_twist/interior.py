import sys
from collections import Counter
from tp import *
fn = sys.argv[1]
c = Counter(); ex = []
for q, d, P, j, osz, even, vals in rows(fn):
    p, r = params(q)
    deg, h = hodge(q, d, j)
    vs = vertices(q, d, j)
    bad = [x for x in vs if vals[x] != tp_p(x, h)]
    if not bad:
        continue
    lo, hi = min(h), max(h)
    inner = [x for x in bad if lo < x < hi]
    c[(bool(inner), len(bad))] += 1
    if inner and len(ex) < 12:
        ex.append((P, j, h, vals, [tp_p(x, h) for x in range(deg + 1)]))
print(c)
for e in ex: print(e)
