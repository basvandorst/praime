"""Loop 5: three-point cycles of the Legendre graph of irreducibles, exact in F_q[t].
L[i,j] = (f_i / f_j) for distinct irreducibles f_i, f_j of degree n (q = 1 mod 4 => symmetric by reciprocity; also q = 3 with n even).
T3 = sum over unordered triangles {i,j,k} of L_ij L_jk L_ki = Tr(L^3)/6.   Normalised: t3 = T3 / C(I_n, 3).
Random-sign prediction: t3 = 0 (each triangle product is a product of three 'independent' signs).
Also: T4 = Tr(L^4) decomposition check (our u = 2 anomaly) and the eigenvalue cubic moment.
Cases: q = 5, n = 2, 3, 4; q = 13, n = 2, 3; q = 3, n = 2, 4, 6; q = 7 (3 mod 4) with n even: 2, 4.
Outputs exact integers T3 and the ratio to C(I,3), and the same for the two-point check sum_{i<j} L_ij (should be 0 by the sign symmetry? printed).
"""
import sys, math, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi
for q, ns in [(5, [2, 3, 4]), (13, [2, 3]), (3, [2, 4, 6]), (7, [2, 4]), (17, [2, 3])]:
    for n in ns:
        P = list(irreducibles(n, q)); I = len(P)
        if I < 3: continue
        L = np.zeros((I, I), dtype=np.int64)
        for i in range(I):
            for j in range(I):
                if i != j: L[i, j] = jacobi(P[i], P[j], q)
        sym = bool((L == L.T).all())
        L3 = np.trace(L @ L @ L); T3 = L3 // 6 if sym else None
        ntri = math.comb(I, 3)
        L2 = L @ L; T4 = np.trace(L2 @ L2)
        e = L[np.triu_indices(I, 1)].sum()
        print('q=%2d n=%d: I=%4d symmetric=%s  Tr L^3 = %d  T3 = %s  t3 = T3/C(I,3) = %s   | two-point sum_{i<j} L_ij = %d  (of %d)  Tr L^4 = %d' %
              (q, n, I, sym, L3, T3, ('%.6f' % (T3 / ntri)) if T3 is not None else '-', e, I * (I - 1) // 2, T4), flush=True)
