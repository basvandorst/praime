import math
from tri_lib import small_irreducibles, order_t, powt
_info = []
for g in small_irreducibles(8):
    d = g.bit_length() - 1
    if d < 2: continue
    e = order_t(g)
    _info.append((d, e, [powt(i, g) for i in range(e)]))
def wloc(ex, n):
    w = 1.0
    for d, e, pw in _info:
        if d >= n: continue
        s = 1
        for x in ex: s ^= pw[x % e]
        if s == 0: return 0.0
        w /= 1 - 2.0 ** -d
    return w
def gcd4(n, a, b, c):
    return math.gcd(math.gcd(n, a), math.gcd(b, c))
def odd_irr_stats(path, nlo, nhi):
    from collections import defaultdict
    st = defaultdict(lambda: [0, 0.0, 0.0, 0])
    fr = defaultdict(lambda: [0, 0])
    with open(path) as fh:
        for line in fh:
            n, a, b, c, r, c1, c2 = map(int, line.split())
            if n < nlo or n > nhi or r < 0: continue
            fr[n][r % 2] += 1
            if r % 2 == 0 or gcd4(n, a, b, c) != 1: continue
            p = 8.0 / n * wloc((n, a, b, c), n)
            s = st[n % 8]; s[0] += r == 1; s[1] += p; s[2] += p * (1 - p); s[3] += 1
    return st, fr
