# gapH163: trivial pointwise bound of the residual Q = sum_v q_v at Y = 1e8, compared with mu (item 5):
# q_v = (E_v - kappa_v K_v) - g_v(phi_v); |q_v| <= [v present](1 + kappa_v K_v) + sup|g_v|.
import sys, math, json, numpy as np
sys.path.insert(0, '.')
from common import *
CP = 0.692543094
out = {}
for Y0 in (10**8, 10**9):
    hull, edges = hull_edges(Y0)
    V = len(hull) - 2
    mu = CP * Y0 ** (1/3) * (0.5 - BETA) * math.log(Y0)
    sKK = 0.0; nE = 0
    for q, p, k, xm in edges:
        n = q * p; lam = 2 * n ** 1.5 / math.sqrt(Y0 + 1); kapv = CP * (lam / 2) ** (1/3)
        sKK += kapv * (k - 1); nE += 1
    tab = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz") if Y0 == 10**8 else None
    supg = None
    if tab is not None:
        F, M, kap = tab["F"], tab["M"], tab["kap"]; G = F - kap[:, None] * M; G -= G.mean(1, keepdims=True); supg = float(np.abs(G).max(1).sum())
    r = dict(V=V, edges=nE, mu=mu, sum_kappaK=sKK, sum_supg=supg, trivialQ=(nE + sKK + (supg or 0)), ratio=(nE + sKK + (supg or 0)) / mu)
    out[str(Y0)] = r
    print(f"Y={Y0:.0e}: V={V} edges={nE} mu={mu:.1f} sum kappa K = {sKK:.1f} sum sup|g| = {supg}; trivial |Q| bound = {r['trivialQ']:.1f} = {r['ratio']:.2f} mu")
json.dump(out, open('ref_qtriv.json', 'w'), indent=1)
