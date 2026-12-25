"""Orbits of AGL(1, F_Q) on monic sextics modulo the constant term (= the h35 windows, 5 prescribed coefficients),
and on 3 prescribed coefficients, by BFS over generators (lam = primitive root, a in an F_2-basis). Compared with
the registered formulas (PREDICTION.txt)."""
import sys, math
from lib29 import pari
r = int(sys.argv[1]); k = int(sys.argv[2]); Q = 2**r
g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x"); prim = pari.ffprimroot(g)
gp = [g**i for i in range(r)]
def elem(c):
    e = 0*g; i = 0
    while c:
        if c & 1: e = e + gp[i]
        c >>= 1; i += 1
    return e
E = [elem(c) for c in range(Q)]; idx = {str(E[c]): c for c in range(Q)}
def key(e): return idx[str(e)]
gens = [(prim, E[0])] + [(E[1] if E[1] == prim**0 else prim**0, gp[i]) for i in range(r)]
one = prim**0
gens = [(prim, 0*g)] + [(one, gp[i]) for i in range(r)]
def apply(cs, lam, a):
    G = x**6 + sum(E[cs[i]] * x**(5 - i) for i in range(k))
    H = pari.subst(G, 'x', lam * x + a) / lam**6
    return tuple(key(pari.polcoef(H, 5 - i)) for i in range(k))
seen = set(); n_orb = 0
import itertools
for cs in itertools.product(range(Q), repeat=k):
    if cs in seen: continue
    n_orb += 1; stack = [cs]
    while stack:
        u = stack.pop()
        if u in seen: continue
        seen.add(u)
        for lam, a in gens:
            v = apply(u, lam, a)
            if v not in seen: stack.append(v)
g3 = math.gcd(3, Q - 1) - 1; g5 = math.gcd(5, Q - 1) - 1
pred3 = 2*Q + 1 + math.gcd(3, Q - 1)
pred5 = Q**3 + Q**2 + (Q**3 + (g3 + g5)*Q + Q - 2 - g3 - g5)//(Q - 1)
print('r', r, 'Q', Q, 'k', k, 'orbits', n_orb, 'predicted', pred3 if k == 3 else pred5, 'match', n_orb == (pred3 if k == 3 else pred5))
