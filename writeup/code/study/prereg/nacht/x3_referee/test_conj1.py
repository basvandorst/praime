import sys
from collections import defaultdict
from f2 import deriv2, sqrt2, clmul
for d in [int(x) for x in sys.argv[1].split(',')]:
    lst = set(int(l, 2) for l in open('tb_list_d%d.txt' % d))
    T = defaultdict(list)
    allA = set()
    for low in range(0, 1 << d, 2):
        L = low | (1 << d)
        dL = deriv2(L)
        if not dL: continue
        A = sqrt2(dL)
        allA.add(A)
        if L in lst:
            E2 = L ^ (clmul(clmul(A, A), 2))
            T[A].append(sqrt2(E2))
    bad = 0
    sizes = defaultdict(int)
    for A in allA:
        S = set(T[A])
        sizes[len(S)] += 1
        if not S: continue
        if len(S) & (len(S) - 1):
            bad += 1; continue
        e0 = next(iter(S))
        V = set(e ^ e0 for e in S)
        if any((u ^ v) not in V for u in V for v in V):
            bad += 1
    print('d=%d: #A=%d, C1 exceptions %d, distribution of #T(A): %s' % (d, len(allA), bad, dict(sorted(sizes.items()))))
