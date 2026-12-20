import sys
from f2 import lam2
def anf(vals, n):
    a = list(vals)
    for i in range(n):
        for m in range(1 << n):
            if m >> i & 1:
                a[m] ^= a[m ^ (1 << i)]
    return [m for m in range(1 << n) if a[m]]
for d in [int(x) for x in sys.argv[1].split(',')]:
    idx = list(range(2, d - 1, 2))
    n = len(idx)
    vals = []
    for m in range(1 << n):
        L = (1 << d) | 2
        for j, i in enumerate(idx):
            if m >> j & 1:
                L |= 1 << i
        vals.append(1 if lam2(L) != lam2(L ^ 1) else 0)
    terms = anf(vals, n)
    print('d=%d GL over F_2: b1 ANF in c_%s: ' % (d, idx), ' + '.join('1' if t == 0 else '*'.join('c%d' % idx[j] for j in range(n) if t >> j & 1) for t in terms), ' TB count', vals.count(0), 'of', 1 << n)
