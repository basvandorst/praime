from lib import loadD
from pf import factor, ps, deg
from sigpred import pmulmod2
from collections import Counter
def full(n, u): return (1 << n) ^ 3 ^ (u << 1) ^ (u << 2)
for g in (1, 2, 3, 5):
    h = (g << 1) ^ (g << 2)
    for n in range(6, 19):
        D = loadD(n); U = 0; S2 = 0; cnt = 0
        for u, b in enumerate(D):
            v = u ^ g
            if b and v < len(D) and D[v] and u < v:
                P = full(n, u); U ^= pmulmod2(P, P ^ h); cnt += 1
        fac = Counter(factor(U)) if U else {}
        print('h', ps(h), 'n', n, 'pairs', cnt, 'U', ' * '.join('(%s)^%d' % (ps(q), e) for q, e in sorted(fac.items())) if U else 0)
