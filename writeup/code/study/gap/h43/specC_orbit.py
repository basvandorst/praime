"""Does the AGL(1) orbit of spec C = (1, 0, 0, 0, zeta) (zeta of order 3) or spec D = (0, 0, zeta, 0, 1) meet F_2^5?
Full enumeration of the Q(Q-1) images at r = 4, 6, 8."""
from lib29 import pari
x = pari("'x")
for r in [4, 6, 8]:
    Q = 2**r; g = pari(f"ffgen(2^{r}, 'g)"); p = pari.ffprimroot(g); z = p**((Q-1)//3); one = p**0
    gp = [g**i for i in range(r)]
    def elem(c):
        e = 0*g; i = 0
        while c:
            if c & 1: e = e + gp[i]
            c >>= 1; i += 1
        return e
    for name, G in [('C', x**6 + x**5 + z*x), ('D', x**6 + z*x**3 + x)]:
        hits = 0; orbit = set()
        for lc in range(1, Q):
            lam = elem(lc)
            for ac in range(Q):
                H = pari.subst(G, 'x', lam*x + elem(ac)) / lam**6
                cs = tuple(str(pari.polcoef(H, i)) for i in range(1, 6)); orbit.add(cs)
                if all(pari.polcoef(H, i) in (0*g, one) for i in range(1, 6)): hits += 1
        print('r', r, 'spec', name, 'orbit size', len(orbit), 'images in F_2^5:', hits, flush=True)
