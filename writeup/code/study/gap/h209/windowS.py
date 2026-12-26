#!/usr/bin/env python3
"""h209: the realised narrow sum, its passage-level and harmonic-level l^1 masses, and the first
harmonic T(1) = sum_theta e(c_0)G_1, at every Y of a window. Vectorised by passage with reduceat.
Also the block's vertex count mu_block = #{x: alpha_x >= a_x}, so that the saving actually needed
(C_nar = o(mu)) can be read against the trivial bound sum|B_theta|.
Usage: windowT.py Y0 NY X out.json"""
import sys, json, math
import numpy as np

STRIDE = int(float(sys.argv[5])) if len(sys.argv) > 5 else 1
Y0, NY, X = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3])
out = sys.argv[4]
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
x2 = xs * xs
xf = xs.astype(np.float64)
W = int(1.145 * (Y0 / (X + 1) ** 3) ** (-1 / 3)) + 3
ks_f = np.arange(1, W + 1, dtype=np.float64)

rec = {kk: np.empty(NY) for kk in
       ("Cnar", "l1B", "T1abs", "l1G1", "mu", "P", "Ctilt")}
for i in range(NY):
    Y = Y0 + i * STRIDE
    alpha = (Y % xs) / xf
    beta = (Y % x2) / x2.astype(np.float64)
    gamma = Y / xf ** 3
    kb = np.outer(beta, ks_f)
    val = np.outer(gamma, ks_f * ks_f) + np.abs(kb - np.rint(kb))
    kmin = np.argmin(val, axis=1)
    mn = val[np.arange(len(xs)), kmin]
    k = (kmin + 1).astype(np.int64)
    a = 1.0 - mn
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * gamma ** (-1 / 6)
    rec["mu"][i] = float(np.sum(alpha >= a))
    rec["Ctilt"][i] = float(psi.sum())
    kn = k[nar]
    jn = np.rint(kn * beta[nar]).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
    xnar = xs[nar]
    psin = psi[nar]
    if len(xnar) == 0:
        for kk in rec: rec[kk][i] = 0.0
        continue
    newrun = np.ones(len(xnar), dtype=bool)
    newrun[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1])
                  | (np.diff(xnar) != 1))
    start = np.flatnonzero(newrun)
    B = np.add.reduceat(psin, start)                       # exact passage sums
    ph = -jn * xnar.astype(np.float64) / kn                # e(-j x / k) per x
    g_re = np.add.reduceat(np.cos(2 * np.pi * ph), start)
    g_im = np.add.reduceat(np.sin(2 * np.pi * ph), start)
    Lv = nn[start] + jn[start] / kn[start]
    c0 = 2.0 * np.sqrt(Y * Lv)
    z_re = np.cos(2 * np.pi * (c0 % 1.0)); z_im = np.sin(2 * np.pi * (c0 % 1.0))
    T_re = float(np.sum(z_re * g_re - z_im * g_im))
    T_im = float(np.sum(z_re * g_im + z_im * g_re))
    rec["Cnar"][i] = float(B.sum())
    rec["l1B"][i] = float(np.abs(B).sum())
    rec["T1abs"][i] = math.hypot(T_re, T_im)
    rec["l1G1"][i] = float(np.sum(np.hypot(g_re, g_im)))
    rec["P"][i] = len(start)

Y13 = Y0 ** (1 / 3)
r = {kk: v for kk, v in rec.items()}
res = dict(Y0=Y0, NY=NY, X=X, Y13=round(Y13, 2),
           mu_mean=round(float(r["mu"].mean()), 2),
           mu_over_Y13=round(float(r["mu"].mean()) / Y13, 4),
           P_mean=round(float(r["P"].mean()), 2),
           l1B_mean_over_Y13=round(float(r["l1B"].mean()) / Y13, 4),
           l1B_mean_over_mu=round(float(r["l1B"].mean() / r["mu"].mean()), 4),
           l1G1_mean_over_Y13=round(float(r["l1G1"].mean()) / Y13, 4),
           Cnar_rms=round(float(np.sqrt((r["Cnar"] ** 2).mean())), 3),
           Cnar_max=round(float(np.abs(r["Cnar"]).max()), 3),
           Cnar_max_over_mu=round(float(np.abs(r["Cnar"]).max() / r["mu"].mean()), 4),
           Cnar_max_over_l1B=round(float(np.max(np.abs(r["Cnar"]) / r["l1B"])), 4),
           Cnar_rms_over_l1B=round(float(np.sqrt((r["Cnar"] ** 2).mean()) / r["l1B"].mean()), 4),
           T1_max=round(float(r["T1abs"].max()), 3),
           T1_rms=round(float(np.sqrt((r["T1abs"] ** 2).mean())), 3),
           T1_max_over_l1G1=round(float(np.max(r["T1abs"] / r["l1G1"])), 4),
           T1_max_over_Y13=round(float(r["T1abs"].max()) / Y13, 4),
           Ctilt_max_over_mu=round(float(np.abs(r["Ctilt"]).max() / r["mu"].mean()), 4),
           )
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
