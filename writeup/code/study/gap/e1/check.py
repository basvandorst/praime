# Independent check (q = 2, bit integers, Ben-Or test, no product sieve): class counts at n = 13, 14 and the m = 2 closed form.
from collections import Counter
import importlib.util, sys, io, contextlib
src = open('special.py').read().split("random.seed")[0]
exec(src)
for n in (13, 14):
    irr = [f for f in range(1 << n, 1 << (n+1)) if irreducible(f)]
    for m in (2, 7):
        N = Counter((f >> (n-m)) & ((1 << m)-1) for f in irr)
        vals = [N[c] for c in range(1 << m)]
        print("n", n, "m", m, "irreducibles", len(irr), "min", min(vals), "max", max(vals), "distinct", len(set(vals)))
    # m = 2 closed form: elements F_n(j) = 2^(n-2) + Re(i^-j S)/2, S = -(-1-i)^n; n = 13 prime: I = (F - [subfield F_1 term]) / n
    if n == 13:
        S = -(-1-1j)**n
        for c1 in (0, 1):
            for c2 in (0, 1):
                j = (c1 + 2*c2) % 4; F = round(2**(n-2) + 0.5*(S*(1j)**(-j)).real)
                # degree-1 elements a in F_2: charpoly (x+a)^13: c1 = 13a = a, c2 = C(13,2) a = 0
                sub = sum(1 for a in (0, 1) if (a % 2, (78*a) % 2) == (c1, c2))
                true = sum(1 for f in irr if ((f >> (n-1)) & 1, (f >> (n-2)) & 1) == (c1, c2))
                print("  n=13 class", c1, c2, "formula", (F - sub)//13, "enumerated", true)
