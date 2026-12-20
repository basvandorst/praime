from dirm import *
from lib import irr
from collections import Counter
def fold(f, k):
    r = 0
    while f: r ^= f & ((1 << k) - 1); f >>= k
    return r
for k in (3, 5, 7, 9):
    Mo = Modulus((1 << k) | 1)
    ns = list(range(k + 1, 25))
    res = Mo.class_counts(ns)
    bad = 0; worst = 0
    for n in ns:
        true = Counter(fold(f, k) for f in irr(n))
        for r, v in res[n].items():
            worst = max(worst, abs(v.imag), abs(v.real - round(v.real)))
            if round(v.real) != true.get(r, 0): bad += 1
        if sum(true.values()) != sum(true.get(r, 0) for r in res[n]): bad += 1000
    print("k", k, "factors", [bin(p) for p in Mo.P], "|G|", len(Mo.chars), "mismatches", bad, "worst %.1e" % worst)
