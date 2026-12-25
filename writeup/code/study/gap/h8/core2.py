# Equal-degree triples (j,j,j) at depth 2 and 3 (m = j+2, j+3): deviations from the mean, as multiples of h/q^k.
from collections import Counter
from lib8 import *
for q, j, m in [(2,2,4),(3,2,4),(5,2,4),(2,3,5),(3,3,5),(2,3,6),(2,4,6),(3,4,6)]:
    n = 3*j; h = q**(n-m)
    D = triple_counts(q, n, m, degsets={(j,j,j)})
    tot = sum(D[c] for c in all_classes(q, m)); mean = tot / q**m
    vals = Counter(D[c] for c in all_classes(q, m))
    devs = sorted((v - mean, k) for v, k in vals.items())
    print(q, "j", j, "m", m, "h", h, "mean", mean, "distinct", len(vals), "dev:count", [(round(d, 3), k) for d, k in devs][:16], flush=True)
