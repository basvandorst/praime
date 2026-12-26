import sys, math, json, numpy as np
from common import *
from sympy import factorint
Y0 = int(float(sys.argv[1]))
d = np.load(f"tables_{Y0}.npz"); Nn, F, M, kap = (d[k] for k in ("Nn", "F", "M", "kap"))
Gt = F - kap[:, None] * M; Gt = Gt - Gt.mean(1, keepdims=True)
T = Y0 ** (1 / 6); ell = (0.5 - BETA) * math.log(Y0)
un, inv = np.unique(Nn, return_inverse=True)
def sqfree(n):
    s = 1
    for p, e in factorint(int(n)).items():
        if e % 2: s *= p
    return s
sf = np.array([sqfree(n) for n in un]); us, cinv = np.unique(sf, return_inverse=True); ms = np.sqrt(un // sf).astype(int)
Sn_grid = np.zeros((len(un), NPHI)); np.add.at(Sn_grid, inv, Gt)
NT = 4000; th = (np.arange(NT) + 0.5) / NT
def eval_row(i, phi):
    g = phi * NPHI - 0.5; i0 = np.floor(g).astype(int); w = g - i0
    return Sn_grid[i, i0 % NPHI] * (1 - w) + Sn_grid[i, (i0 + 1) % NPHI] * w
pred_n = float((Sn_grid ** 2).mean(1).sum()); pred_c = 0.0
for j in range(len(us)):
    idx = np.where(cinv == j)[0]; tot = np.zeros(NT)
    for i in idx: tot += eval_row(i, (-ms[i] * th) % 1.0)
    pred_c += float((tot ** 2).mean())
var_ind = float((Gt ** 2).mean(1).sum())
print(f"Y0={Y0:.0e} T={T:.2f} ell={ell:.4f}: indep/(T^2 ell)={var_ind/(T**2*ell):.4f} same-n/(T^2 ell^2)={pred_n/(T*ell)**2:.4f} class/(T^2 ell^2)={pred_c/(T*ell)**2:.4f} same-n/indep/ell={pred_n/var_ind/ell:.3f} harmonic gain={pred_c/pred_n:.3f}")
json.dump(dict(Y0=Y0, T=T, ell=ell, var_ind=var_ind, pred_n=pred_n, pred_c=pred_c), open(f"classpred_{Y0}.json", "w"))
