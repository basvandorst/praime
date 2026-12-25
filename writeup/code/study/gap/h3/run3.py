# Depth-1 core: D_{n/2}(c) against the number of perfect squares in the class. Usage: run3.py q n   (m = n/2 + 1)
import sys, itertools
from collections import Counter, defaultdict
from lib_h3 import *
q = int(sys.argv[1]); n = int(sys.argv[2]); m = n // 2 + 1; k = n - m; j = n // 2
A = defaultdict(int)
for a in monics(q, j): A[cls(a, m)] += 1
D = {}; Sq = {}
for c in itertools.product(range(q), repeat=m):
    D[c] = sum(na * A.get(gmul(c, ginv(ca, q), q), 0) for ca, na in A.items())
    Sq[c] = sum(1 for a in monics(q, j) if gpow(cls(a, m), 2, q) == c)
ct = Counter((D[c], Sq[c]) for c in D)
print("q=%d n=%d m=%d h=%d  (D_{n/2}, #squares in class): count" % (q, n, m, q ** k))
for key in sorted(ct): print("  ", key, ct[key])
# is D a function of #squares?
f = defaultdict(set)
for c in D: f[Sq[c]].add(D[c])
print("D determined by #squares:", all(len(v) == 1 for v in f.values()), {s: sorted(v) for s, v in f.items()})
