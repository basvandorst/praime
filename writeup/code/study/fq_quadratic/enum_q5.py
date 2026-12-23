import sys
sys.path.insert(0, '.')
from fqvar import irreducibles, jacobi, squarefree_monics, checks
from fractions import Fraction
q = 5; n = 4
assert checks(q)
irr = irreducibles(n, q); I = len(irr)
for d in [6, 7]:
    tot2 = 0; D = 0; ng = 0
    for g in squarefree_monics(d, q):
        ng += 1; s = 0; cop = 0
        for f in irr:
            j = jacobi(f, g, q)
            if j: cop += 1; s += j
        tot2 += s * s; D += cop
    print("q=5 n=%d d=%d #g=%d I=%d  V'=%s=%.6f  V=%.6f" % (n, d, ng, I, Fraction(tot2, D), tot2 / D, tot2 / (ng * I)), flush=True)
