import sys
from dirichlet import *
from laws import load_pos
from lib import irr
from collections import Counter
K = int(sys.argv[1])
ns = list(range(K + 1, 25))
out, _ = class_counts(K, ns)
P = load_pos("hist_train.txt")
bad = 0; worst = 0
for n in ns:
    L = irr(n)
    true = Counter(f & ((1 << K) - 1) for f in L)
    for u, v in out[n].items():
        worst = max(worst, abs(v.imag), abs(v.real - round(v.real)))
        if round(v.real) != true[u]: bad += 1
print("K", K, "class mismatches", bad, "worst rounding error %.2e" % worst)
