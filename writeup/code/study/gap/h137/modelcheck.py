# gapH137: Task B consistency check of the comb model against the exact identity, h131 convention (band z = Y^0.41, LAMBDA = 40).
# S_f = sum_v mean_phi f_v (model mean vertex count), S_m = sum_v kappa_v mean_phi m_v (model mean of sum_e kappa_e K_e),
# identity says sum_e kappa_e K_e = mu + 1 - c' + O(curv) exactly, so S_m should be mu (up to the lambda <= 40 truncation) and S_f - S_m the model's finite-size excess.
import sys, math, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/369893850648/scratchpad/gapH137/h131')
import common
Y0 = 10 ** 8; CP = 0.692543094
Q, Pp, Nn, S, n_max = common.directions(Y0)
phi, lam = common.phases(Y0, Nn)
print(f"directions {len(Q)}, n_max {n_max}, lambda range {lam.min():.3f}..{lam.max():.1f}")
F, M = common.profile_tables(lam, S, Nn)          # rows: profiles over the phi grid (NPHI)
kap = CP * (lam / 2) ** (1 / 3)
mf = F.mean(axis=1); mm = M.mean(axis=1)
S_f = mf.sum(); S_m = (kap * mm).sum(); S_r = (mf - kap * mm).sum()
mu = CP * Y0 ** (1 / 3) * math.log(Y0 ** 0.09)
print(f"S_f = sum mean f_v = {S_f:.2f}; S_m = sum kappa_v mean m_v = {S_m:.2f}; S_r = S_f - S_m = {S_r:.2f}; mu(band 0.41) = {mu:.2f}")
# by lambda band
for lo, hi in [(0, 0.25), (0.25, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 8), (8, 16), (16, 40)]:
    m = (lam >= lo) & (lam < hi)
    print(f"  lambda [{lo},{hi}): dirs {m.sum():5d} sum mean f {mf[m].sum():8.2f} sum kappa mean m {(kap[m]*mm[m]).sum():8.2f} sum mean r {(mf[m]-kap[m]*mm[m]).sum():+8.2f}")
# exact hull at this Y0 for comparison (edge table in the same band)
hull, edges = common.hull_edges(Y0)
Y13 = Y0 ** (1 / 3)
kK = sum(CP * Y13 * q / xm * (k - 1) for (q, p, k, xm) in edges)
lam_e = np.array([2 * (q * p) ** 1.5 / math.sqrt(Y0 + 1) for (q, p, k, xm) in edges])
print(f"exact at Y0: V = {len(hull)}, sum_e kappa_e K_e = {kK:.2f}, edges with lambda > 40: {(lam_e > 40).sum()}, their kappa K sum {sum(CP*Y13*q/xm*(k-1) for (q,p,k,xm),l in zip(edges, lam_e) if l > 40):.2f}")
