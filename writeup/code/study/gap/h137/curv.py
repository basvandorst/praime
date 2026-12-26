# gapH137: the identity's exact error: sum_e ell_e/x_mid - ln(A/(z+1)) (curvature part only) and the norm-based n-split count.
import math, numpy as np
from edges import edge_table, CP
for Y in [10**8+7, 10**9+7, 10**10+19]:
    H, z, A, R = edge_table(Y)
    xm, q, p, K, n, lam, kap, w, dx = R.T
    curv = np.sum(dx/xm) - math.log(A/(z+1))
    bound = np.sum(dx**3/(12*xm**3))
    norm = q**2 + p**2; n0 = Y**(1/3-0.05)
    print(f"Y={Y}: sum ell/x_mid - ln(A/(z+1)) = {curv:+.3e} (midpoint-rule bound {-bound:+.3e}); times c'Y^(1/3): {CP*Y**(1/3)*curv:+.4f}; "
          f"edges with q^2+p^2 <= n0={n0:.0f}: {(norm<=n0).sum()} (lemma bound {0.4775*n0:.0f}), their sum_w {w[norm<=n0].sum():+.1f}; "
          f"max ell/x = {np.max(dx/xm):.3e}, 2/Y^(1/4) = {2/Y**0.25:.3e}")
