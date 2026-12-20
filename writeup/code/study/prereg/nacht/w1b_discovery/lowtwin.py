from lib import loadD
from pf import factor, ps, deg
from collections import Counter
def full(n, u): return (1 << n) ^ 3 ^ (u << 1) ^ (u << 2)
for g in (1, 2, 3):
    h = (g << 1) ^ (g << 2); dh = deg(h)
    for n in range(6, 20):
        D = loadD(n); T = 0; c = 0
        for u, b in enumerate(D):
            v = u ^ g
            if b and D[v]:
                P = full(n, u)
                if not (P >> dh) & 1:
                    T ^= P; c += 1
        fac = Counter(factor(T)) if T else {}
        print('h', ps(h), 'n', n, 'c', c, ' * '.join('(%s)^%d' % (ps(q), e) for q, e in sorted(fac.items())) if T else 0)
