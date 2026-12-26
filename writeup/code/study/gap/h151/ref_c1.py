# gapH151: continuum check of C_1. Sum_v E g^2 = sum_n d_band(n) sigma_n^2 exactly; continuum: (6/pi^2) ell * int sigma^2(n) dn.
import sys, math, numpy as np
for Y0 in (10**8, 10**12):
    d = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz"); Nn, F, M, kap = (d[k] for k in ("Nn","F","M","kap"))
    G = F - kap[:, None] * M; G = G - G.mean(1, keepdims=True); Eg2 = (G**2).mean(1)
    un, inv = np.unique(Nn, return_inverse=True); dn = np.bincount(inv); sig2 = np.bincount(inv, weights=Eg2) / dn
    T = Y0 ** (1/6); ell = 0.09 * math.log(Y0); rho = 6 / math.pi**2
    tot = Eg2.sum()
    # trapezoid in n over present n (sigma^2 as a function of n), from n=1
    I_n = np.trapezoid(sig2, un.astype(float))
    cont = rho * ell * I_n
    for N0 in (5, 10, 20, 50):
        s = un <= N0
        print(f"Y0={Y0:.0e}: share of Var_indep from n<={N0}: {Eg2[Nn<=N0].sum()/tot:.3f}; discrete sum there {(dn[s]*sig2[s]).sum():.2f} vs continuum {rho*ell*np.trapezoid(sig2[s], un[s].astype(float)):.2f}")
    print(f"Y0={Y0:.0e}: Var_indep={tot:.2f}; continuum (6/pi^2) ell int sigma^2 dn = {cont:.2f} (ratio {tot/cont:.3f}); C_1 measured {tot/(T*T*ell):.4f}, continuum {cont/(T*T*ell):.4f}; I_lambda = int lam^-1/3 sig^2 dlam = {I_n/((2/3)*2**(-2/3)*T*T):.4f}")
