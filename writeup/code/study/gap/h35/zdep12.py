from lib29 import pari, weights
r = 12; Q = 2**r; g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x"); one = g**0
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
for o in [3, 7]:
    z0 = g**((Q-1)//o)
    for k in range(1, o):
        if __import__('math').gcd(k, o) != 1: continue
        z = z0**k
        print('order', o, 'k', k, 'C:', stats(x**6 + x**5 + z*x + one), 'D:', stats(x**6 + z*x**3 + x), flush=True)
