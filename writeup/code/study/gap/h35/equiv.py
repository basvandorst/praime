"""Check the affine-equivalence claim: for zeta a 5th power, {x^6 + zeta x + c} and {x^6 + x + c} have the same
factorisation-type multiset (map x -> lambda x with lambda^5 = zeta). Also the direct check that spec C is not moved
into F_2 by x -> lambda x + a: list the coefficient vectors of the orbit at r = 6."""
from lib29 import pari
r = 6; Q = 2**r; g = pari(f"ffgen(2^{r}, 'g)"); x = pari("'x"); one = g**0
gp = [g**i for i in range(r)]
def elem(c):
    e = 0*g; i = 0
    while c:
        if c & 1: e = e + gp[i]
        c >>= 1; i += 1
    return e
zeta = g**((Q-1)//3)
# 5th root of zeta: solve lambda^5 = zeta by search
lam = next(elem(c) for c in range(1, Q) if elem(c)**5 == zeta)
from collections import Counter
def types(G):
    return Counter(tuple(sorted((int(pari.poldegree(f)), int(e)) for f, e in zip(*pari.factor(G + elem(c))))) for c in range(Q))
tA = types(x**6 + zeta*x + one); t1 = types(x**6 + x + one)
print('spec A (zeta) vs x^6+x+1 factorisation-type multisets equal:', tA == t1, '| lambda^5 = zeta found:', lam**5 == zeta)
# spec C: orbit under x -> lambda x + a, normalised monic; does any member have all coefficients in F_2 (after dropping the constant)?
G = x**6 + x**5 + zeta*x + one
inF2 = 0; total = 0
for lc in range(1, Q):
    lam = elem(lc)
    for ac in range(Q):
        a = elem(ac)
        H = pari.subst(G, 'x', lam*x + a); H = H / pari.polcoef(H, 6)
        coeffs = [pari.polcoef(H, i) for i in range(1, 6)]
        total += 1
        if all(cf == 0 or cf == one for cf in coeffs): inF2 += 1
print('spec C: affine images with x^1..x^5 coefficients in F_2:', inF2, 'of', total)
