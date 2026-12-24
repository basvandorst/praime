# Exact pair term at and around the self-dual point d ~ n: Pi(n,d) = sum_{f != f' irreducible deg n} sum_{g sqfree monic deg d} (ff'/g)  (integer),
# and its normalisations: per modulus (/#g), per ordered pair (/(I_n (I_n - 1))), and the second moment ratio V' = sum_g S_g^2 / sum_g I_n(g).
import sys
from fractions import Fraction
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q = int(sys.argv[1]); pairs = [tuple(int(y) for y in x.split(':')) for x in sys.argv[2:]]
irr = {}
for n, d in pairs:
    if n not in irr: irr[n] = irreducibles(n, q)
    gs = list(squarefree_monics(d, q)); I = len(irr[n]); S2 = 0; D = 0; mean = 0
    for g in gs:
        v = [jacobi(f, g, q) for f in irr[n]]; s = sum(v); S2 += s * s; D += sum(1 for x in v if x); mean += s
    Pi = S2 - D; ng = len(gs)
    print('q=%d n=%d d=%d #g=%d I_n=%d | sum S^2 = %d, D = %d, Pi = %d | Pi/#g = %s = %.4f | Pi/(#g I(I-1)) = %s = %.5f | V\' = %s = %.5f | mean S = %s' % (q, n, d, ng, I, S2, D, Pi, Fraction(Pi, ng), Pi / ng, Fraction(Pi, ng * I * (I - 1)), Pi / (ng * I * (I - 1)), Fraction(S2, D), S2 / D, Fraction(mean, ng)), flush=True)
