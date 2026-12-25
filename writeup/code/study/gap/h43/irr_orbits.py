"""Per orbit (c1 = 0 | Tr(c2/c1^2) = 0 | = 1): split the window count into irreducible sextics, squares of irreducible
cubics, cubes of irreducible quadratics, sixth powers of linears. Checks which part makes PP coincide between orbits."""
import sys
from lib29 import pari
r = int(sys.argv[1]); Q = 2**r
g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x")
gp = [g**i for i in range(r)]
def elem(c):
    e = 0*g; i = 0
    while c:
        if c & 1: e = e + gp[i]
        c >>= 1; i += 1
    return e
E = [elem(c) for c in range(Q)]
reps = {'c1=0': (0, 0), 'Tr=0': (1, 0), 'Tr=1': None}
def tr(e):
    s = e; t = e
    for _ in range(r - 1):
        t = t**2; s = s + t
    return s
one = g**0
reps['Tr=1'] = (1, next(c for c in range(Q) if tr(E[c]) == one))
import itertools
for name, (c1, c2) in reps.items():
    cnt = {6: 0, 3: 0, 2: 0, 1: 0}
    head = x**6 + E[c1] * x**5 + E[c2] * x**4
    for l3, l2, l1, l0 in itertools.product(range(Q), repeat=4):
        fa = pari.factor(head + E[l3] * x**3 + E[l2] * x**2 + E[l1] * x + E[l0])
        if len(fa[1]) == 1:
            cnt[int(pari.poldegree(fa[0][0]))] += 1
    print('r', r, name, 'rep', (c1, c2), 'irreducible sextics', cnt[6], 'cubic^2', cnt[3], 'quadratic^3', cnt[2], 'linear^6', cnt[1], 'PP', sum(cnt.values()), flush=True)
