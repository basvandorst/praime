"""Independent check of the sweep DP in r4.py: same candidate intervals, exact ILP (scipy milp)
over elementary segments; plus an explicit cover check of the ILP solution."""
import numpy as np, math
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from r4 import candidates, min_cover
for e in (10, 12, 13):
    N = 10 ** e; s = N ** 0.2
    for cm in (0.5, 1):
        m = max(1, round(cm * s))
        L, H, C, Q0, Q1 = candidates(N, m, max(4, int(2 * N ** 0.1)), 8)
        dp = min_cover(L, H, C, Q0, Q1)
        pts = np.unique(np.clip(np.concatenate([L, H, [Q0, Q1]]), Q0, Q1))
        mids = (pts[:-1] + pts[1:]) / 2
        A = lil_matrix((len(mids), len(L)))
        for i in range(len(L)):
            sel = np.where((mids >= L[i]) & (mids <= H[i]))[0]
            for t in sel: A[t, i] = 1
        res = milp(C.astype(float), constraints=LinearConstraint(A.tocsr(), lb=1, ub=np.inf),
                   integrality=np.ones(len(L)), bounds=Bounds(0, 1))
        x = np.round(res.x).astype(int)
        cov = (A.tocsr() @ x >= 1).all()
        print(f'N=1e{e} m={m}: DP {dp}  ILP {int(round(res.fun))}  ILP cover valid {cov}  '
              f'chosen {x.sum()} intervals, status {res.status}')
