# gapH144: the cross-n part explained by harmonic coherence inside squarefree classes n = s m^2 (phases m*theta_s).
import sys, math, json, numpy as np
from common import *
from sympy import factorint
Y0 = int(float(sys.argv[1])); H = float(sys.argv[2]); nY = int(sys.argv[3]); seed = int(sys.argv[4])
d = np.load(f"tables_{Y0}.npz"); Q, Pp, Nn, S, F, M, kap = (d[k] for k in ("Q", "Pp", "Nn", "S", "F", "M", "kap"))
Gt = F - kap[:, None] * M; Gt = Gt - Gt.mean(1, keepdims=True)
T = Y0 ** (1 / 6); ell = (0.5 - BETA) * math.log(Y0)
un, inv = np.unique(Nn, return_inverse=True)
def sqfree(n):
    s = 1
    for p, e in factorint(int(n)).items():
        if e % 2: s *= p
    return s
sf = np.array([sqfree(n) for n in un]); us, cinv = np.unique(sf, return_inverse=True)
ms = np.sqrt(un // sf).astype(int)
# (a) window measurement grouped by class
rng = np.random.default_rng(seed); HY = int(2 * math.sqrt(Y0) * H); Ys = np.sort(Y0 + rng.integers(0, HY, nY))
Sn = np.zeros((nY, len(un)))
for it, Y in enumerate(Ys):
    phi, lam = phases(int(Y), Nn); g = interp_rows(Gt, phi); Sn[it] = np.bincount(inv, weights=g, minlength=len(un))
Sc = np.zeros((nY, len(us)))
for j in range(len(us)): Sc[:, j] = Sn[:, cinv == j].sum(1)
var_tot = Sn.sum(1).var(ddof=1); diag_n = Sn.var(0, ddof=1).sum(); diag_c = Sc.var(0, ddof=1).sum()
print(f"Y0={Y0:.0e} H={H:g}: Var R={var_tot:.2f}; same-n diag={diag_n:.2f}; same-class diag={diag_c:.2f}; residual cross between classes={var_tot-diag_c:.2f} ({(var_tot-diag_c)/var_tot:+.3f}); classes with >=2 members: {int((np.bincount(cinv)>=2).sum())} of {len(us)}")
# (b) model prediction of the class-coherent variance: theta grid, S_{s m^2}(phi = {-m theta})
NT = 4000; th = (np.arange(NT) + 0.5) / NT
Sn_grid = np.zeros((len(un), NPHI)); np.add.at(Sn_grid, inv, Gt)      # S_n(phi) tables
def eval_row(i, phi):  # S_n table row i at phases phi (array)
    g = phi * NPHI - 0.5; i0 = np.floor(g).astype(int); w = g - i0
    return Sn_grid[i, i0 % NPHI] * (1 - w) + Sn_grid[i, (i0 + 1) % NPHI] * w
pred_c = 0.0; pred_n = float((Sn_grid ** 2).mean(1).sum())
for j in range(len(us)):
    idx = np.where(cinv == j)[0]
    tot = np.zeros(NT)
    for i in idx: tot += eval_row(i, (-ms[i] * th) % 1.0)
    pred_c += float((tot ** 2).mean())
print(f"model prediction: same-n coherent={pred_n:.2f} ({pred_n/(T*ell)**2:.4f}); class-coherent (harmonics m theta)={pred_c:.2f} ({pred_c/(T*ell)**2:.4f}); harmonic gain {pred_c/pred_n:.3f}")
# contribution of the m>=2 members: classes by max m
json.dump(dict(Y0=Y0, H=H, var_tot=var_tot, diag_n=diag_n, diag_c=diag_c, pred_n=pred_n, pred_c=pred_c), open(f"classes_{Y0}_H{H:g}.json", "w"))
