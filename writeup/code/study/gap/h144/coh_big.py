# gapH144: coherent-divisor prediction at larger Y with a lambda cap (share above the cap is < 1e-3 at 1e8).
import sys, math, time, json, numpy as np
import common
from common import *
Y0 = int(float(sys.argv[1])); LAM = float(sys.argv[2]); CP = 0.692543094
common.LAMBDA = LAM
t0 = time.time()
Yp0 = Y0 + 1; n_max = int((LAM * math.sqrt(Yp0) / 2) ** (2 / 3)); smax = Y0 ** (1 - 2 * BETA)
dirs = []
for q in range(1, isqrt(n_max) + 1):
    for p in range(q, min(int(smax * q) + 1, n_max // q) + 1):
        if p / q >= smax or gcd(q, p) != 1: continue
        dirs.append((q, p))
Q = np.array([v[0] for v in dirs], dtype=np.int64); Pp = np.array([v[1] for v in dirs], dtype=np.int64); Nn = Q * Pp
S = np.array([pow(int(p), -1, int(q)) if q > 1 else 0 for q, p in dirs], dtype=np.int64) / Q
phi0, lam0 = phases(Y0, Nn)
F, M = profile_tables(lam0, S, Nn)
kap = CP * (lam0 / 2) ** (1 / 3)
G = F - kap[:, None] * M; G = G - G.mean(1, keepdims=True)
D = len(Q); T = Y0 ** (1 / 6); ell = (0.5 - BETA) * math.log(Y0)
un, inv = np.unique(Nn, return_inverse=True); dn = np.bincount(inv)
Sn = np.zeros((len(un), NPHI)); np.add.at(Sn, inv, G)
w = (Sn ** 2).mean(1); var_coh = float(w.sum()); var_ind = float((G ** 2).mean(1).sum())
sig2 = np.bincount(inv, weights=(G ** 2).mean(1)) / dn
var_full = float((dn ** 2 * sig2).sum())
lam_n = 2 * un ** 1.5 / math.sqrt(Y0 + 1)
sh05 = float(w[lam_n < 0.5].sum() / var_coh)
print(f"Y0={Y0:.0e} LAM={LAM} D={D} n_max={n_max} T={T:.3f} ell={ell:.4f} tables {time.time()-t0:.0f}s")
print(f"Var_coh={var_coh:.2f} Var_indep={var_ind:.2f} Var_coh/(T^2 ell^2)={var_coh/(T*ell)**2:.4f} Var_coh/T^2={var_coh/T**2:.4f} Var_indep/(T^2 ell)={var_ind/(T**2*ell):.4f} eff={var_coh/var_full:.3f} share(lam<0.5)={sh05:.3f}")
json.dump(dict(Y0=Y0, LAM=LAM, D=D, T=T, ell=ell, var_coh=var_coh, var_ind=var_ind, var_full=var_full, share05=sh05), open(f"cohbig_{Y0}.json", "w"))
np.savez_compressed(f"tables_{Y0}.npz", Q=Q, Pp=Pp, Nn=Nn, S=S, F=F, M=M, kap=kap)
