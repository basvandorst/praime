"""Local model of the lattice hull above a convex curve (curvature kappa, random tangent slope).
Direction (q,p') with lambda = kappa q^3. Lattice lines of that slope are spaced 1/q in intercept; the first
line above the tangent line has gap D=(m+phi)/q, phi uniform. Points on a line above the curve: |u|<sqrt(2D/kappa),
in units of the spacing q: width W_m = 2 sqrt(2(m+phi)/lambda). Supporting line = first m with >=1 point;
edge iff >=2 points. Vertex residual r = a*delta, delta*q = (m+phi) - lambda v^2/2 at the extreme points v.
r/(2p)^(1/3) = (delta q) lambda^(-1/3)  (kappa = 2p/a^3).
Vertex count V = (2/pi^2) I * int kappa^(1/3) da,  I = int_0^inf lambda^(-1/3) P_edge(lambda) dlambda,
so c' = V/(p^(1/3) ln(A/z)) = 2^(1/3) (2/pi^2) I.
"""
import numpy as np, json, sys
from math import pi

def P_edge_and_counts(lam, nphi=4000, M=400):
    """P_edge(lambda) and E[#points on edge | edge] under independent uniform phases per line."""
    phi = (np.arange(nphi) + 0.5) / nphi
    alive = np.ones(nphi)           # prob all earlier lines empty
    pe = np.zeros(nphi); ecount = np.zeros(nphi)
    for m in range(M):
        W = 2 * np.sqrt(2 * (m + phi) / lam)
        p1 = np.minimum(W, 1.0)                       # P(>=1 point)
        p2 = np.clip(W - 1.0, 0.0, 1.0)               # P(>=2 points)
        # E[count ; count>=2] = sum_{k>=2} P(count>=k)
        k = np.arange(2, int(W.max()) + 3)
        pk = np.clip(W[None, :] - k[:, None] + 1.0, 0.0, 1.0)
        ec = pk.sum(axis=0)
        pe += alive * p2; ecount += alive * ec
        alive *= (1 - p1)
        if alive.max() < 1e-12: break
    return pe.mean(), (ecount.mean() / pe.mean() if pe.mean() > 0 else 0.0)

def integral_I(lmax=400.0, n=4000):
    # substitute lam = t^(3/2): lam^(-1/3) dlam = (3/2) dt  -> I = (3/2) int_0^{lmax^(2/3)} P_edge(t^(3/2)) dt
    tmax = lmax ** (2 / 3)
    t = (np.arange(n) + 0.5) / n * tmax
    vals = np.array([P_edge_and_counts(float(tt ** 1.5), nphi=400, M=400)[0] for tt in t])
    return 1.5 * vals.mean() * tmax, t, vals

def mc_residuals(N=2_000_000, lmax=400.0, seed=1):
    """Monte Carlo of the model: sample lambda with density prop. to lambda^(-1/3) (edge measure), phi, phases.
    Returns residuals rho = r/p^(1/3) of both endpoints of every edge found, and points-per-edge."""
    rng = np.random.default_rng(seed)
    lam = lmax * rng.random(N) ** 1.5
    phi = rng.random(N)
    done = np.zeros(N, bool)
    rho = []; npts = []
    for m in range(400):
        idx = np.nonzero(~done)[0]
        if len(idx) == 0: break
        l = lam[idx]; f = phi[idx]
        W = 2 * np.sqrt(2 * (m + f) / l)
        theta = rng.random(len(idx))                  # phase of the lattice points on this line, v = theta + k
        # points with |v| < W/2: k in (-W/2 - theta, W/2 - theta)
        kmin = np.floor(-W / 2 - theta) + 1; kmax = np.ceil(W / 2 - theta) - 1
        cnt = np.maximum(0, kmax - kmin + 1).astype(int)
        hit = cnt >= 1
        done[idx[hit]] = True
        edge = cnt >= 2
        e = idx[edge]
        if len(e):
            vlo = theta[edge] + kmin[edge]; vhi = theta[edge] + kmax[edge]
            dq_lo = (m + f[edge]) - l[edge] * vlo ** 2 / 2
            dq_hi = (m + f[edge]) - l[edge] * vhi ** 2 / 2
            s = 2 ** (1 / 3) * l[edge] ** (-1 / 3)
            rho.append(dq_lo * s); rho.append(dq_hi * s); npts.append(cnt[edge])
    rho = np.concatenate(rho); npts = np.concatenate(npts)
    return rho, npts

if __name__ == "__main__":
    I, t, vals = integral_I()
    Cv = 2 / pi ** 2 * I
    cprime = 2 ** (1 / 3) * Cv
    # P_edge table
    tab = {str(round(float(l), 3)): round(P_edge_and_counts(l)[0], 4) for l in [0.1, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64, 128]}
    rho, npts = mc_residuals()
    qs = [0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0]
    quant = {str(q): round(float(np.quantile(rho, q)), 4) for q in qs}
    hist, edges = np.histogram(rho, bins=20, range=(0, 2.2))
    dens0 = hist[0] / len(rho) / 0.11            # density per unit rho near 0 (first bin)
    out = dict(I=I, C_v=Cv, cprime=cprime, P_edge=tab, mean_rho=float(rho.mean()), quantiles=quant,
               hist=(hist / len(rho)).round(5).tolist(), hist_edges=edges.round(2).tolist(),
               density0_firstbin=float(dens0), one_over_cprime=1 / cprime,
               mean_pts_per_edge=float(npts.mean()), frac_two_point_edges=float((npts == 2).mean()),
               n_edges=int(len(npts)))
    print(json.dumps(out, indent=1))
    np.save("model_rho.npy", rho)
