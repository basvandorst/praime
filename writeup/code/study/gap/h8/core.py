# Depth-1 core of the triple count: D_core(c) = #{(a,b,d): all degrees < m, abd in c}, at the first m with a core
# (m0 = floor(n/3)+1) and one deeper. Distinct values, frequencies, affine-orbit constancy, polynomial-in-q look.
import sys, json
from collections import Counter
from lib8 import *

def core(q, n, m):
    degsets = {(a, b, n - a - b) for a in range(m) for b in range(m) if 0 <= n - a - b < m}
    return triple_counts(q, n, m, degsets), degsets

out = {}
cases = [(2, 3, 2), (3, 3, 2), (5, 3, 2), (7, 3, 2),
         (2, 4, 3), (3, 4, 3), (5, 4, 3),
         (2, 5, 3), (3, 5, 3), (5, 5, 3),
         (2, 6, 3), (3, 6, 3), (5, 6, 3),
         (2, 6, 4), (3, 6, 4),
         (2, 7, 4), (3, 7, 4),
         (2, 8, 4), (3, 8, 4),
         (2, 9, 4), (3, 9, 4),
         (2, 9, 5), (2, 10, 5), (2, 11, 5), (2, 12, 5)]
for q, n, m in cases:
    D, degsets = core(q, n, m)
    vals = Counter(D[c] for c in all_classes(q, m))
    # affine orbits of classes: c -> class of f(t + s) and f(l t)/l^n ... use translation t -> t + s only (cheap)
    # value as function of top coefficient c1 (= -sum of roots) alone?
    byc1 = defaultdict(set)
    for c in all_classes(q, m): byc1[c[0]].add(D[c])
    h = q ** (n - m)
    rec = dict(q=q, n=n, m=m, h=h, degsets=sorted(degsets), ndistinct=len(vals),
               values=sorted((v, k) for v, k in vals.items()),
               mean=sum(D[c] for c in all_classes(q, m)) / q ** m,
               const_on_c1=all(len(s) == 1 for s in byc1.values()))
    out[f"{q}_{n}_{m}"] = rec
    print(q, n, m, "h", h, "degs", sorted(degsets), "distinct", len(vals), "values(val:count)", rec["values"][:12], "mean %.3f" % rec["mean"], "const on c1:", rec["const_on_c1"], flush=True)
json.dump(out, open("core.json", "w"), indent=1)
