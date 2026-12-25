# Depth 2: is the core count at level m a function of (core counts of the parent class at level m-1, #squares in class)?
import sys, itertools
from collections import defaultdict
from lib_h3 import *
q = int(sys.argv[1]); n = int(sys.argv[2])
def Dvec(m):
    k = n - m; core = [j for j in range(n + 1) if k < j < m]
    H = {}
    for j in set(core) | {n - j for j in core}:
        A = defaultdict(int)
        for a in monics(q, j): A[cls(a, m)] += 1
        H[j] = A
    out = {}
    for c in itertools.product(range(q), repeat=m):
        out[c] = tuple(sum(na * H[n - j].get(gmul(c, ginv(ca, q), q), 0) for ca, na in H[j].items()) for j in core)
    return core, out
for m in range(n // 2 + 2, n):
    core1, D1 = Dvec(m - 1); core2, D2 = Dvec(m)
    Sq = {}
    for c in D2:
        Sq[c] = sum(1 for a in monics(q, n // 2) if gpow(cls(a, m), 2, q) == c) if n % 2 == 0 else 0
    f = defaultdict(set); g = defaultdict(set)
    for c in D2:
        parent = c[:m - 1]
        f[(D1[parent], Sq[c])].add(D2[c]); g[(D1[parent],)].add(D2[c])
    amb_f = sum(1 for v in f.values() if len(v) > 1); amb_g = sum(1 for v in g.values() if len(v) > 1)
    print("q=%d n=%d m=%d core %s: distinct D-vectors %d; keys (parent,squares) %d, ambiguous %d; keys (parent) %d, ambiguous %d" % (q, n, m, core2, len(set(D2.values())), len(f), amb_f, len(g), amb_g))
