import sys
from collections import Counter
from f2 import *
from predict import classify

for d in [int(x) for x in sys.argv[1].split(',')]:
    tb = set(int(l, 2) for l in open('tb_list_d%d.txt' % d))
    c = Counter()
    for low in range(0, 1 << d, 2):
        L = low | (1 << d)
        a, sq, pred = classify(L)
        c[(sq, pred, L in tb)] += 1
    print(d, sorted(c.items()), flush=True)
