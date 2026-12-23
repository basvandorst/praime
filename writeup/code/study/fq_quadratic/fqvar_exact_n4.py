import sys, math
sys.path.insert(0, '.')
from fqvar import irreducibles, jacobi, squarefree_monics, pgcd, deg
from fractions import Fraction
q = 3; n = 4
irr = irreducibles(n, q); I = len(irr)
for d in [9, 10]:
    tot2 = 0; D = 0; ng = 0
    for g in squarefree_monics(d, q):
        ng += 1
        s = 0; cop = 0
        for f in irr:
            j = jacobi(f, g, q)
            if j: cop += 1; s += j
        tot2 += s * s; D += cop
    V = Fraction(tot2, ng * I); Vp = Fraction(tot2, D)
    print('n=%d d=%d #g=%d  V=%s=%.5f  V\'=sum S^2/sum I_n(g)=%.5f  (predicted: 1 + O(q^-d/2) for d >= 2n+2 = %d)' % (n, d, ng, V, float(V), float(Vp), 2*n+2), flush=True)
