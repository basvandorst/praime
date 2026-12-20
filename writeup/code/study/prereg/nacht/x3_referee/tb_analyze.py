import sys
from collections import Counter
from fq import *
from core import Comp
K = Field(1)
irr = irreducibles(K, 7)
for d in [int(x) for x in sys.argv[1].split(',')]:
    lst = [int(l, 2) for l in open('tb_list_d%d.txt' % d)]
    tot = Counter(); cls = Counter()
    for Li in range(1 << d, 1 << (d + 1), 2):
        L = [(Li >> i) & 1 for i in range(d + 1)]
        if not pderiv(L): continue
        C = Comp(K, L, irr)
        alltame = all(not inf['wild'] for inf in C.info)
        sqf = all(inf['mu'] == 1 for inf in C.info)
        key = (C.a, 'tame' if alltame else 'wild')
        tot[key] += 1
        if Li in set(lst):
            cls[key] += 1
    print('d=%d TB by (a, all-tame?): ' % d, {k: '%d/%d' % (cls[k], tot[k]) for k in sorted(tot)})
