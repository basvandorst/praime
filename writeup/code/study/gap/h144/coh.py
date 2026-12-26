# gapH144 step 1: coherent-divisor prediction of Var R from the model profiles (no data), plus divisor arithmetic.
import sys, math, time, json, numpy as np
from common import *
Y0 = int(float(sys.argv[1])); CP = 0.692543094
t0 = time.time()
Q, Pp, Nn, S, n_max = directions(Y0)
phi0, lam0 = phases(Y0, Nn)
F, M = profile_tables(lam0, S, Nn)
kap = CP * (lam0 / 2) ** (1 / 3)
Rt = F - kap[:, None] * M                      # r_v(phi) on the grid (D, NPHI)
G = Rt - Rt.mean(1, keepdims=True)             # g_v(phi)
D = len(Q); T = Y0 ** (1 / 6); ell = (0.5 - BETA) * math.log(Y0)
print(f"Y0={Y0:.0e} D={D} n_max={n_max} T={T:.3f} ell={ell:.4f} tables {time.time()-t0:.0f}s", flush=True)
# group by n
un, inv = np.unique(Nn, return_inverse=True)
dn = np.bincount(inv)                           # d_band(n) for each n present
Sn = np.zeros((len(un), NPHI))
np.add.at(Sn, inv, G)
var_coh = float((Sn ** 2).mean(1).sum())        # sum_n E_phi S_n^2
var_ind = float((G ** 2).mean(1).sum())         # sum_v E_phi g_v^2
# divisor-structure decomposition: S_n = d_n * gbar_n + (deviation); gbar = mean over divisors
gbar = Sn / dn[:, None]
var_bar = float(((dn[:, None] * gbar) ** 2).mean(1).sum())   # same as var_coh (identity) -- keep as check
sig2_n = np.array([ (G[inv == i] ** 2).mean() for i in range(len(un)) ])   # mean E g^2 over the divisors of n
var_fullcoh = float((dn ** 2 * sig2_n).sum())   # if all divisors had identical profiles: sum d_n^2 sigma^2
# coherence efficiency per n: E S_n^2 / (d_n^2 sigma_n^2)
eff = (Sn ** 2).mean(1) / np.maximum(dn ** 2 * sig2_n, 1e-30)
w = (Sn ** 2).mean(1)
print(f"Var_coh = {var_coh:.3f}  Var_indep = {var_ind:.3f}  ratio {var_coh/var_ind:.3f};  full-coherence sum d^2 sigma^2 = {var_fullcoh:.3f}; weighted coherence efficiency {np.sum(w)/var_fullcoh:.3f}")
print(f"Var_coh/T^2 = {var_coh/T**2:.4f}   Var_coh/(T^2 ell^2) = {var_coh/(T*ell)**2:.4f}   Var_indep/(T^2 ell) = {var_ind/(T**2*ell):.4f}")
# by lambda decile: contribution to var_coh and mean d_n
lam_n = 2 * un ** 1.5 / math.sqrt(Y0 + 1)
for lo, hi in ((0, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 8), (8, 16), (16, 40)):
    s = (lam_n >= lo) & (lam_n < hi)
    if s.sum(): print(f"  lambda [{lo},{hi}): n-count {s.sum():5d} mean d_band {dn[s].mean():.2f} mean d^2 {np.mean(dn[s]**2):.2f} share of Var_coh {w[s].sum()/var_coh:.3f} share of Var_indep {np.array([ (G[inv==i]**2).mean(1).sum() for i in np.where(s)[0]]).sum()/var_ind:.3f} eff {np.sum(w[s])/np.sum(dn[s]**2*sig2_n[s]):.3f}")
json.dump(dict(Y0=Y0, D=D, T=T, ell=ell, var_coh=var_coh, var_ind=var_ind, var_fullcoh=var_fullcoh, un=un.tolist(), dn=dn.tolist(), w=w.tolist(), sig2=sig2_n.tolist()), open(f"coh_{Y0}.json", "w"))
np.savez_compressed(f"tables_{Y0}.npz", Q=Q, Pp=Pp, Nn=Nn, S=S, F=F, M=M, kap=kap)
print("done", round(time.time() - t0), "s")
