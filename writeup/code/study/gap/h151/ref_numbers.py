# gapH151 referee: own evaluation of the h144 quantities from the profile tables (tables from gapH144, read-only).
# Own code for: Var_indep, Var_coh (same-n), class-coherent variance (own theta grid, own squarefree split), C_1 and the
# integral prefactor, direction count vs (6/pi^2) ell N and ell N, shares.
import sys, math, json, numpy as np
from math import gcd, isqrt
Y0 = int(float(sys.argv[1])); BETA = 0.41; NPHI = 50
d = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Q, Pp, Nn, S, F, M, kap = (d[k] for k in ("Q","Pp","Nn","S","F","M","kap"))
T = Y0 ** (1/6); ell = (0.5 - BETA) * math.log(Y0); CP = 0.692543094
lam = 2 * Nn.astype(float) ** 1.5 / math.sqrt(Y0 + 1)
assert np.allclose(kap, CP * (lam/2) ** (1/3)), "kappa convention"
assert np.all(Nn == Q * Pp) and all(gcd(int(q), int(p)) == 1 for q, p in zip(Q, Pp))
G = F - kap[:, None] * M; G = G - G.mean(1, keepdims=True)
Eg2 = (G ** 2).mean(1)                                   # E_phi g_v^2 per direction
var_ind = Eg2.sum()
un, inv = np.unique(Nn, return_inverse=True); dn = np.bincount(inv)
Sn = np.zeros((len(un), NPHI)); np.add.at(Sn, inv, G)
w_n = (Sn ** 2).mean(1); var_coh = w_n.sum()
lam_n = 2 * un.astype(float) ** 1.5 / math.sqrt(Y0 + 1)
print(f"Y0={Y0:.0e} D={len(Q)} T={T:.3f} ell={ell:.4f} n_max={Nn.max()}")
print(f"Var_indep={var_ind:.3f} /(T^2 ell)={var_ind/(T*T*ell):.4f}   Var_coh={var_coh:.3f} /(T^2 ell^2)={var_coh/(T*ell)**2:.4f}  same-n factor (coh/indep/ell)={var_coh/var_ind/ell:.4f}  share lam<0.5: {w_n[lam_n<0.5].sum()/var_coh:.3f}")
# --- integral prefactor check: sigma^2(lambda) = mean Eg2 in lambda bins; I = int lam^{-1/3} sigma^2 dlam
edges = np.concatenate([np.linspace(0, 1, 21), np.linspace(1.1, 4, 30), np.linspace(4.2, lam.max()+1e-9, 40)])
I = 0.0; cnt_check = 0.0
for a, b in zip(edges[:-1], edges[1:]):
    s = (lam >= a) & (lam < b)
    if s.sum() == 0: continue
    I += (0.5*(a+b)) ** (-1/3) * Eg2[s].mean() * (b - a)
# direction density: #dirs with lambda in dlam = rho * ell * dn, dn/dlam = (2/3) 2^{-2/3} T^2 lam^{-1/3}; rho = 1 (no primitivity) or 6/pi^2
nmax_eff = Nn.max()
cnt = len(Q)                       # all directions with n <= n_max
pred_full = ell * nmax_eff; pred_prim = 6/math.pi**2 * ell * nmax_eff
print(f"direction count {cnt} vs ell*n_max={pred_full:.0f} vs (6/pi^2) ell n_max={pred_prim:.0f}  (ratio to prim {cnt/pred_prim:.3f})")
for rho, name in ((1.0, "rho=1"), (6/math.pi**2, "rho=6/pi^2")):
    C1 = rho * (2/3) * 2 ** (-2/3) * I
    print(f"  I=int lam^-1/3 sigma^2 = {I:.4f}; C_1 with {name} and dn=(2/3)2^-2/3 T^2 lam^-1/3: {C1:.4f}; with the note's 1/3: {rho*(1/3)*2**(-2/3)*I:.4f}; measured Var_indep/(T^2 ell) = {var_ind/(T*T*ell):.4f}")
# --- class-coherent prediction with own squarefree split (trial division) and own theta grid
def sqf(n):
    s = 1; m = n; p = 2
    while p * p <= m:
        e = 0
        while m % p == 0: m //= p; e += 1
        if e % 2: s *= p
        p += 1
    return s * m
sf = np.array([sqf(int(n)) for n in un]); ms = np.sqrt(un // sf).astype(int); assert np.all(sf * ms * ms == un)
us, cinv = np.unique(sf, return_inverse=True)
NT = 6000; th = (np.arange(NT) + 0.5) / NT
def row(i, phi):
    g = phi * NPHI - 0.5; i0 = np.floor(g).astype(int); w = g - i0
    return Sn[i, i0 % NPHI] * (1 - w) + Sn[i, (i0 + 1) % NPHI] * w
pred_c = 0.0; pred_c_m1 = 0.0
for j in range(len(us)):
    idx = np.where(cinv == j)[0]; tot = np.zeros(NT)
    for i in idx: tot += row(i, (-ms[i] * th) % 1.0)
    pred_c += (tot ** 2).mean()
print(f"class-coherent (own grid {NT}): {pred_c:.3f} /(T^2 ell^2)={pred_c/(T*ell)**2:.4f}  harmonic gain {pred_c/var_coh:.4f}; classes {len(us)}, with >=2 members {(np.bincount(cinv)>=2).sum()}")
json.dump(dict(Y0=Y0, var_ind=float(var_ind), var_coh=float(var_coh), pred_c=float(pred_c), I=float(I), cnt=int(cnt), ell=ell, T=T), open(f"numbers_{Y0}.json","w"))
