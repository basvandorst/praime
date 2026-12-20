from dirm import *
from validate_counts import formula
ns = list(range(10, 41))
for k in (3, 5, 7, 9):
    Mo = Modulus((1 << k) | 1)
    res = Mo.class_counts(ns)
    row = []
    for n in ns:
        N = formula(n); U = len(res[n])
        disp = sum((v.real - N / U) ** 2 for v in res[n].values())
        row.append("%d:%.2f" % (n, U * disp * n * n / 2 ** n))
    print("k=%d" % k, " ".join(row))
