# gapH136 item 6: the exact control variate C(Y) = sum_edges ell_e / <ell>_law(x_e) (tiling identity weighted by the law) is nearly constant in Y.
import math, numpy as np
from common import hull_edges
Y0 = 10 ** 8; CP = 0.692543094; rng = np.random.default_rng(1360)
Ys = Y0 + rng.integers(0, int(200 * math.sqrt(Y0)), 200)
C = []; V = []; Cq = []
for Y in Ys:
    hull, edges = hull_edges(int(Y)); V.append(len(hull))
    C.append(sum(q * (k - 1) / (xm / (CP * Y0 ** (1 / 3))) for (q, p, k, xm) in edges))
    Cq.append(sum(q / (xm / (CP * Y0 ** (1 / 3))) for (q, p, k, xm) in edges))   # the kappa-weighted edge count (k=2 part)
C = np.array(C); V = np.array(V, float); Cq = np.array(Cq)
print(f"control variate C = sum ell_e/<ell>_law: mean {C.mean():.2f} sd {C.std(ddof=1):.3f} (mu = c' Y^(1/3) ln(A/z) = {CP*Y0**(1/3)*math.log(Y0**0.09):.2f}); sd V {V.std(ddof=1):.2f}; corr(C,V) {np.corrcoef(C,V)[0,1]:+.3f}")
print(f"sum_e kappa_e (edges weighted q/<ell>): mean {Cq.mean():.2f} sd {Cq.std(ddof=1):.2f} corr with V {np.corrcoef(Cq,V)[0,1]:+.3f}")
