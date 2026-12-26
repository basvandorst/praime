# gapH131 Task B2: response kernel data.  usage: kernel.py Y0 NY seed  -> kernel_Y0_seed.npz
# Per random Y: V, edges (q, k, x_mid) for <ell>(x), phi_v, bin counts N[band, bin], and the table sums Ptilde = sum f_v(phi_v), Mt_q = sum q_v m_v(phi_v).
import sys, math, time, json, numpy as np
from common import *
Y0 = int(float(sys.argv[1])); NY = int(sys.argv[2]); seed = int(sys.argv[3])
rng = np.random.default_rng(seed)
HY = int(200 * math.sqrt(Y0))
Ys = np.sort(Y0 + rng.integers(0, HY, NY))
Q, Pp, Nn, S, n_max = directions(Y0)
D = len(Q); print(f"Y0={Y0} D={D} n_max={n_max}", flush=True)
phi0, lam0 = phases(Y0, Nn)
t0 = time.time(); F, M = profile_tables(lam0, S, Nn); print("tables", round(time.time() - t0, 1), "s", flush=True)
bands = [0.5, 1, 2, 4, 8, 40.01]; NB = len(bands) - 1; NBIN = 20
band = np.digitize(lam0, bands) - 1          # -1 for lambda < 0.5
xv = np.sqrt(Y0 * Q / Pp)                     # tangent point
V = np.zeros(NY); N = np.zeros((NY, NB, NBIN)); Pt = np.zeros(NY); Mt = np.zeros(NY); Bpts = np.zeros(NY)
edge_x = []; edge_l = []; edge_n = []
t0 = time.time()
for it, Y in enumerate(Ys):
    hull, edges = hull_edges(int(Y))
    V[it] = len(hull)
    for (q, p, k, xm) in edges:
        edge_x.append(xm); edge_l.append(q * (k - 1)); edge_n.append(q * p)
    Bpts[it] = 1 + sum(e[2] - 1 for e in edges)
    phi, lam = phases(int(Y), Nn)
    b = np.minimum((phi * NBIN).astype(int), NBIN - 1)
    ok = band >= 0
    np.add.at(N[it], (band[ok], b[ok]), 1)
    Pt[it] = interp_rows(F, phi).sum(); Mt[it] = (Q * interp_rows(M, phi)).sum()
    if it % 200 == 0: print(it, round(time.time() - t0, 1), "s", flush=True)
edge_x = np.array(edge_x); edge_l = np.array(edge_l, float); edge_n = np.array(edge_n)
np.savez(f"kernel_{Y0}_{seed}.npz", Ys=Ys, V=V, N=N, Pt=Pt, Mt=Mt, B=Bpts, Q=Q, Pp=Pp, Nn=Nn, S=S, lam0=lam0, F=F, M=M, xv=xv,
         edge_x=edge_x, edge_l=edge_l, edge_n=edge_n, bands=np.array(bands))
print("done", round(time.time() - t0, 1), "s; mean V", V.mean(), "sd", V.std(ddof=1))
