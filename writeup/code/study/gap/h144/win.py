# gapH144 window measurement of model R: total variance, same-n diagonal, cross-n part; H dependence.
import sys, math, json, numpy as np
from common import *
Y0 = int(float(sys.argv[1])); H = float(sys.argv[2]); nY = int(sys.argv[3]); seed = int(sys.argv[4])
d = np.load(f"tables_{Y0}.npz"); Q, Pp, Nn, S, F, M, kap = (d[k] for k in ("Q", "Pp", "Nn", "S", "F", "M", "kap"))
Rt = F - kap[:, None] * M; Gt = Rt - Rt.mean(1, keepdims=True)
T = Y0 ** (1 / 6); ell = (0.5 - BETA) * math.log(Y0)
un, inv = np.unique(Nn, return_inverse=True)
rng = np.random.default_rng(seed); HY = int(2 * math.sqrt(Y0) * H)
Ys = np.sort(Y0 + rng.integers(0, HY, nY))
Sn = np.zeros((nY, len(un)))
for it, Y in enumerate(Ys):
    phi, lam = phases(int(Y), Nn); g = interp_rows(Gt, phi)
    Sn[it] = np.bincount(inv, weights=g, minlength=len(un))
R = Sn.sum(1)
# detrend linearly in Y (mu drift) for the H=1000 case; report both
Rd = R - np.polyval(np.polyfit(Ys - Y0, R, 1), Ys - Y0)
var_tot = R.var(ddof=1); var_det = Rd.var(ddof=1)
diag = Sn.var(0, ddof=1).sum(); cross = var_tot - diag
lam_n = 2 * un ** 1.5 / math.sqrt(Y0 + 1); s05 = lam_n < 0.5
print(f"Y0={Y0:.0e} H={H:g} nY={nY} seed={seed}: Var R={var_tot:.2f} (detrended {var_det:.2f}) /(T^2 ell^2)={var_tot/(T*ell)**2:.4f} ({var_det/(T*ell)**2:.4f}); diag={diag:.2f} ({diag/(T*ell)**2:.4f}) cross={cross:.2f} ({cross/var_tot:+.3f} of total); mean R={R.mean():.2f}; var of lambda<0.5 part={Sn[:, s05].sum(1).var(ddof=1):.2f}")
json.dump(dict(Y0=Y0, H=H, nY=nY, seed=seed, var=var_tot, var_det=var_det, diag=diag, cross=cross, Ys=Ys.tolist(), R=R.tolist()), open(f"win_{Y0}_H{H:g}_s{seed}.json", "w"))
