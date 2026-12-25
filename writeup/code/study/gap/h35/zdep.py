from lib29 import pari, weights
import sys
r = int(sys.argv[1]); which = sys.argv[2]
Q = 2**r; g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x"); one = g**0
gp = [g**i for i in range(r)]
def elem(c):
    e = 0*g; i = 0
    while c:
        if c & 1: e = e + gp[i]
        c >>= 1; i += 1
    return e
def stats(G):
    N = PP = 0
    for c in range(Q):
        fa = pari.factor(G + elem(c)); exps = [int(v) for v in fa[1]]
        wy, wz = weights(exps); N += wy - wz; PP += 1 if len(exps) == 1 else 0
    return N, PP
res = {}
for zc in range(1, Q):
    z = elem(zc)
    # order of z
    o = int(pari.fforder(z))
    G = x**6 + x**5 + z*x + one if which == 'C' else x**6 + z*x**3 + x
    res.setdefault(o, []).append(stats(G))
for o in sorted(res):
    vals = sorted(set(res[o]))
    print('order', o, 'count', len(res[o]), 'distinct (N,PP):', vals[:6], '...' if len(vals) > 6 else '')
