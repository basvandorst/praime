from tri_lib import *
import math
rows = load('tri_train.txt')
N = 300
D = 12
irr = [g for g in small_irreducibles(D) if g.bit_length() - 1 >= 2]
info = []
for g in irr:
    d = g.bit_length() - 1
    e = order_t(g)
    pw = [powt(i, g) for i in range(e)]
    info.append((d, e, pw))
print('num small irreducibles deg2..%d:' % D, len(info))
def weight(n, k, dmax):
    w = 1.0
    for d, e, pw in info:
        if d > dmax:
            continue
        if pw[n % e] ^ pw[k % e] ^ 1 == 0:
            w = 0.0
            break
        w /= 1 - 2.0 ** -d
    return w
for dmax in (1, 2, 4, 6, 8, 10, 12):
    by = {}
    for n in range(20, N + 1):
        T = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1)
        E = sum(8.0 / n * weight(n, k, dmax) for k in range(1, n) if rows[(n, k)][0] > 0 and swan_odd(n, k))
        b = by.setdefault(n % 8, [0, 0.0])
        b[0] += T; b[1] += E
    tot = [sum(v[0] for v in by.values()), sum(v[1] for v in by.values())]
    print(dmax, 'overall T/E %.3f' % (tot[0] / tot[1]), ' '.join('%d:%d/%.1f' % (r, by[r][0], by[r][1]) for r in sorted(by)))
