"""Loop 5b: n = 2 triangle sums for many q, with controls.
Sets of monic squarefree quadratics over F_q: IRR (irreducible, q(q-1)/2 of them), RED (products of two distinct linears, q(q-1)/2 of them), ALL = IRR u RED.
L[i,j] = (f_i/f_j) (symmetric for even degrees).  T3(X) = Tr(L_X^3)/6 over the set X; also the mixed count: triangles with vertices in IRR
counted by L restricted; plus E2(X) = sum_{i<j} L_ij.  Exact integers.  Primes q = 3..47.
Prediction before the run: T3(IRR) is a polynomial in q on each residue class mod 4 (or mod 8), of degree <= 4 (number of triangles ~ q^6/48 so t3 ~ q^-2).
"""
import sys, math, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, squarefree_monics
def T3_of(P, q):
    I = len(P); L = np.zeros((I, I), dtype=np.int64)
    for i in range(I):
        for j in range(i + 1, I):
            L[i, j] = L[j, i] = jacobi(P[i], P[j], q)
    L2 = L @ L
    return int(np.trace(L2 @ L) // 6), int(L[np.triu_indices(I, 1)].sum()), int(np.trace(L2 @ L2)), I
for q in [int(a) for a in sys.argv[1:]] or [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
    irr = list(irreducibles(2, q)); sq = list(squarefree_monics(2, q)); irrset = set(irr); red = [f for f in sq if f not in irrset]
    a = T3_of(irr, q); b = T3_of(red, q); c = T3_of(sq, q)
    print('q=%2d (mod 4: %d, mod 8: %d): IRR I=%4d T3=%10d E2=%7d Tr4=%12d | RED I=%4d T3=%10d E2=%7d | ALL I=%4d T3=%10d E2=%7d' %
          (q, q % 4, q % 8, a[3], a[0], a[1], a[2], b[3], b[0], b[1], c[3], c[0], c[1]), flush=True)
