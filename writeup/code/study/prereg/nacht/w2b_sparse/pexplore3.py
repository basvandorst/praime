import math
from collections import defaultdict
from tri_lib import small_irreducibles, order_t, powt
info = []
for g in small_irreducibles(8):
    d = g.bit_length() - 1
    if d < 2: continue
    e = order_t(g)
    info.append((d, e, [powt(i, g) for i in range(e)]))
def wloc(ex, n):
    w = 1.0
    for d, e, pw in info:
        if d >= n: continue
        s = 1
        for x in ex: s ^= pw[x % e]
        if s == 0: return 0.0
        w /= 1 - 2.0 ** -d
    return w
by = defaultdict(lambda: [0, 0.0, 0, 0.0, 0])
with open('pent_train.txt') as fh:
    for line in fh:
        n, a, b, c, r, c1, c2 = map(int, line.split())
        if n < 30 or r < 0 or r % 2 == 0: continue
        g = math.gcd(math.gcd(n, a), math.gcd(b, c))
        key = (n % 8, 1 if g == 1 else 2)
        v = by[key]
        v[0] += r == 1; v[1] += 8.0 / n; v[2] += 1
        if g == 1: v[3] += 8.0 / n * wloc((n, a, b, c), n)
for key in sorted(by):
    v = by[key]
    print(key, 'irr', v[0], 'oddrows', v[2], 'irr/(8/n) %.3f' % (v[0] / v[1]), ('irr/(8/n*wloc) %.3f' % (v[0] / v[3])) if v[3] else '')
