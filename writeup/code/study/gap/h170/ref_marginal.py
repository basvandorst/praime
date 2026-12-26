#!/usr/bin/env python3
"""Referee h168 marginal part (loops 1057-1060).
(1) exact M(Y) = sum_x Fbar_{gamma_x}(1-alpha_x) on a block X<x<=2X, Y=1e8, X~Y^0.45,
    against sum_x rho(gamma_x); sawtooth identity check.
(2) total variation in x of the t-density of Fbar_{gamma_x}, integrated in t (the Abel step).
(3) scale-free check Fbar_gamma(t) vs G(t gamma^{-1/3}).
Fbar_gamma(t) = meas{beta' : min_k (k^2 gamma + ||k beta'||) >= t}
              = 1 - meas( union_{k: k^2 gamma < t} union_j (j/k - r_k, j/k + r_k) ), r_k = (t - k^2 gamma)/k.
"""
import numpy as np, json, math, sys

def Fbar(gamma, t):
    """exact measure {beta' in [0,1): m(beta') >= t}."""
    if t <= 0: return 1.0
    ivs = []
    k = 1
    while k * k * gamma < t:
        r = (t - k * k * gamma) / k
        for j in range(k + 1):
            a, b = j / k - r, j / k + r
            ivs.append((max(a, 0.0), min(b, 1.0)))
        k += 1
    if not ivs: return 1.0
    ivs.sort()
    tot = 0.0; ca, cb = ivs[0]
    for a, b in ivs[1:]:
        if a > cb:
            tot += cb - ca; ca, cb = a, b
        else:
            cb = max(cb, b)
    tot += cb - ca
    return 1.0 - tot

def rho(gamma, n=2000):
    """rho(gamma) = int_0^1 m(beta') dbeta' = int_0^infty Fbar_gamma(t) dt (exact Fbar, fine t-grid)."""
    tmax = 1.32 * gamma ** (1 / 3)
    ts = np.linspace(0, tmax, n + 1)
    vals = np.array([Fbar(gamma, t) for t in ts])
    return float(np.trapezoid(vals, ts))

Y = 10 ** 8
X = int(round(Y ** 0.45))
xs = np.arange(X + 1, 2 * X + 1)
gam = Y / xs.astype(float) ** 3
s = ((-Y) % xs) / xs.astype(float)          # 1 - alpha_x = (-Y mod x)/x
out = {"Y": Y, "X": X, "nx": int(len(xs))}

# (1) exact M and sum rho
M = sum(Fbar(g, t) for g, t in zip(gam, s))
# rho on a gamma grid, interpolate (rho smooth); 60 nodes
gg = np.geomspace(gam.min(), gam.max(), 60)
rr = np.array([rho(g) for g in gg])
rho_x = np.interp(np.log(gam), np.log(gg), rr)
Srho = float(rho_x.sum())
out["M_exact"] = M; out["sum_rho"] = Srho; out["M_minus_sum_rho"] = M - Srho
out["rho_over_gamma13_range"] = [float((rr / gg ** (1 / 3)).min()), float((rr / gg ** (1 / 3)).max())]
# sanity: mean of Fbar over alpha uniform equals rho: not needed

# sawtooth identity: for several t, #{x: s_x <= t} vs sum (floor(Y/x+t)-floor(Y/x)) vs tX + sum(psi(Y/x)-psi(Y/x+t))
psi = lambda u: u - np.floor(u) - 0.5
u = Y / xs.astype(float)
ident = []
for t in [0.01, 0.05, 0.1, 0.2]:
    c1 = int((s <= t).sum())
    c2 = int((np.floor(u + t) - np.floor(u)).sum())
    c3 = t * len(xs) + (psi(u) - psi(u + t)).sum()
    ndiv = int((s == 0).sum())
    ident.append({"t": t, "count": c1, "floor_diff": c2, "sawtooth": float(c3), "x_dividing_Y": ndiv})
out["sawtooth_identity"] = ident

# main-term identity: sum_x int t (-dFbar) = sum_x int Fbar dt = sum rho : checked by construction of rho above.

# (2) Abel step: Qtv = int dt sum over gamma-steps |w_{gamma'}(t) - w_gamma(t)|, w = -d/dt Fbar.
# gamma grid over the block (factor 8), fine t grid.
ng, nt = 160, 600
gq = np.geomspace(gam.min(), gam.max(), ng)
tmax = 1.32 * gq.max() ** (1 / 3)
tq = np.linspace(0, tmax, nt + 1)
F = np.array([[Fbar(g, t) for t in tq] for g in gq])      # ng x (nt+1)
w = -np.diff(F, axis=1) / np.diff(tq)                      # densities on t-cells
TV_t = np.abs(np.diff(w, axis=0)).sum(axis=0)              # per t-cell, sum over gamma steps
Qtv = float((TV_t * np.diff(tq)).sum())
out["Abel_TV_integral"] = Qtv
out["sup_w_times_tmax_check"] = float(np.abs(w).max() * tmax)
# also the simpler quantity: int dt |w_gmax - w_gmin| (lower bound of TV)
out["Abel_TV_lower"] = float((np.abs(w[-1] - w[0]) * np.diff(tq)).sum())
# Lipschitz of Fbar in log gamma: sup_t |dFbar/dlog gamma|
dF = np.abs(np.diff(F, axis=0)) / np.diff(np.log(gq))[:, None]
out["sup_dFbar_dloggamma"] = float(dF.max())
out["int_dt_sup_gamma_dF"] = float((dF.max(axis=0)[:-1] * np.diff(tq)).sum())

# (3) scale-free check: Fbar_gamma(t) vs G(u), u = t gamma^{-1/3}, at gamma min and max
us = np.linspace(0, 1.32, 200)
G1 = np.array([Fbar(gq[0], v * gq[0] ** (1 / 3)) for v in us])
G2 = np.array([Fbar(gq[-1], v * gq[-1] ** (1 / 3)) for v in us])
out["scalefree_maxdiff"] = float(np.abs(G1 - G2).max())
out["scalefree_L1diff"] = float(np.trapezoid(np.abs(G1 - G2), us))
out["gamma_range"] = [float(gq[0]), float(gq[-1])]

# exponents
out["exponents"] = {"131/416": 131 / 416, "23/73": 23 / 73, "saving_131": 1 / 3 - 131 / 416, "saving_23": 1 / 3 - 23 / 73,
                    "pair_1/6_2/3_for_psi_sum_at_sqrtY": 5 / 14}
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "ref_marginal.json", "w"), indent=1)
for k, v in out.items(): print(k, v)
