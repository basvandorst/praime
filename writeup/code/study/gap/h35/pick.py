import sys
from lib29 import pari, weights
def stats(r, d, Gspec, j):
    Q = 2**r; g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x"); one = g**0
    zeta = g**((Q-1)//(2**d-1))
    G = 0*x
    for i, coef in Gspec.items():   # coef: integer power of zeta, or None for 0; 'one' -> 1
        G = G + (zeta**coef) * x**i
    gp = [g**i for i in range(r)]
    PP = 0
    for c in range(Q):
        e = 0*g; cc = c; i = 0
        while cc:
            if cc & 1: e = e + gp[i]
            cc >>= 1; i += 1
        fa = pari.factor(G + e)
        if len(fa[1]) == 1: PP += 1
    return PP
d = int(sys.argv[1])
specs = {'A: x^6+z x+1': {6:0, 1:1, 0:0}, 'B: x^6+z x^2+x': {6:0, 2:1, 1:0}, 'C: x^6+x^5+z x+1': {6:0,5:0,1:1,0:0},
         'D: x^6+z x^3+x': {6:0,3:1,1:0}, 'E: x^6+z x^4+x^2+x': {6:0,4:1,2:0,1:0}, 'F: x^6+z x^5+x^3+1': {6:0,5:1,3:0,0:0}}
for name, sp in specs.items():
    print(name, [stats(d*j, d, sp, j) for j in range(1, 4 if d==2 else 3)], 'sizes', [2**(d*j) for j in range(1, 4 if d==2 else 3)])
