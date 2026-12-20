import sys
from collections import defaultdict, Counter
from fq import *
from f2 import deriv2, sqrt2
K = Field(1)
irr = irreducibles(K, 7)
for d in [int(x) for x in sys.argv[1].split(',')]:
    lst = set(int(l, 2) for l in open('tb_list_d%d.txt' % d))
    perA = defaultdict(lambda: [0, 0])
    for low in range(0, 1 << d, 2):
        L = low | (1 << d)
        dL = deriv2(L)
        if not dL: continue
        A = sqrt2(dL)
        perA[A][0] += 1
        perA[A][1] += L in lst
    bytype = defaultdict(Counter)
    for A, (tot, tb) in perA.items():
        Al = [(A >> i) & 1 for i in range(A.bit_length())]
        if len(Al) > 1:
            fac = factor(K, Al, irr)
            typ = tuple(sorted(((deg(p), e, 'x' if p == [0, 1] else ('x+1' if p == [1, 1] else '')) for p, e in fac)))
        else:
            typ = ()
        bytype[typ][(tb, tot)] += 1
    print('d=%d' % d)
    for typ in sorted(bytype, key=lambda t: (sum(a * b for a, b, c in t), t)):
        print('   A type', typ, ' {(TB E count, E total): #A}', dict(bytype[typ]))
