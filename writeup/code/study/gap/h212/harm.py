#!/usr/bin/env python3
"""h212: the TRUE Erdos-Turan input for the narrow sum, against the object h209 section 9 measured.

Per Y on one block, with labels/minimiser exactly as gap/h205/window.py:
  narrow point set  t_x = alpha_x - a_x  (x narrow), N = #,  C_nar = sum psi(t_x)
  true harmonics    W_r = sum_x e(r t_x),  rho_r = |W_r| / N                       <- the Vaaler input
  passage form      V_r = sum_theta e(r c_0) G_r                                   <- Prop 4.2 check
  h209 section 9    S_r = sum_theta |G_1| e(r u Psi),  R_r = |S_r| / sum|G_1|      <- a different object
  full period       |I| vs k per passage;  B_theta = sum_{x in I} psi(t_x);
                    collapse  sum_theta psi(k c_0)  and ideal sum_theta sum_{x in I} psi(c_0 - jx/k)
  dilation          normalised minimal gap of {r nu} mod nothing: Delta_r / Lambda_r  (P6)
Usage: harm.py X RMAX out.json  Y1 Y2 Y3 ...   (Y list on the command line, after the three fixed args)
"""
import sys, json, math
import numpy as np

X, RMAX, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
YS = [int(float(a)) for a in sys.argv[4:]]
RS = list(range(1, RMAX + 1))

xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
x2 = xs * xs
xf = xs.astype(np.float64)

rows = []
for Y in YS:
    Wk = int(1.145 * (Y / (X + 1) ** 3) ** (-1 / 3)) + 3
    ks_f = np.arange(1, Wk + 1, dtype=np.float64)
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
    if nar.sum() == 0:
        continue
    tn = t[nar]; psin = psi[nar]; kn = k[nar]; xnar = xs[nar]
    N = int(nar.sum())
    Cnar = float(psin.sum())
    jn = np.rint(kn * beta[nar]).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)

    # --- true harmonics of the narrow point set (no approximation at all)
    rho = []
    for r in RS:
        z = np.exp(2j * np.pi * r * tn).sum()
        rho.append(abs(z) / N)

    # --- passages
    newp = np.ones(len(xnar), bool)
    newp[1:] = ((kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1]) | (np.diff(xnar) != 1))
    st = np.flatnonzero(newp); en = np.append(st[1:], len(xnar))
    P = len(st)
    ln_I = (en - st).astype(np.int64)
    kp = kn[st]; jp = jn[st]; np_ = nn[st]
    xmid = 0.5 * (xnar[st].astype(np.float64) + xnar[en - 1].astype(np.float64))
    L = np_ + jp / kp
    c0 = 2.0 * np.sqrt(Y * L)
    uPsi = c0 - jp * xmid / kp
    B = np.add.reduceat(psin, st)

    # G_r per passage and the two passage-level sums
    Vr = []; Rr = []
    ph1 = -jn * xnar.astype(np.float64) / kn
    g1 = (np.add.reduceat(np.cos(2 * np.pi * ph1), st)
          + 1j * np.add.reduceat(np.sin(2 * np.pi * ph1), st))
    w1 = np.abs(g1); sw1 = w1.sum()
    for r in RS:
        phr = -r * jn * xnar.astype(np.float64) / kn
        gr = (np.add.reduceat(np.cos(2 * np.pi * phr), st)
              + 1j * np.add.reduceat(np.sin(2 * np.pi * phr), st))
        Vr.append(abs((np.exp(2j * np.pi * r * c0) * gr).sum()) / N)
        Rr.append(abs((w1 * np.exp(2j * np.pi * r * uPsi)).sum()) / sw1)

    # --- full-period collapse (P5)
    full = ln_I == kp
    kc0 = kp * c0
    psi_kc0 = (kc0 - np.floor(kc0)) - 0.5
    ideal = []
    for s, e in zip(st, en):              # exact ideal passage sum, no approximation of t_x
        xx = xnar[s:e].astype(np.float64)
        z = c0[np.searchsorted(st, s)] - jn[s] * xx / kn[s]
        ideal.append(((z - np.floor(z)) - 0.5).sum())
    ideal = np.array(ideal)

    # --- dilation spacing (P6)
    nu = 2.0 * np.sqrt(L)
    gaps = {}
    for r in (1, 2, 4, 8, 16):
        v = np.sort(np.unique(np.round(r * nu, 9)))
        if len(v) > 2:
            d = np.diff(v)
            gaps[r] = [float(d.min()), float(v[-1] - v[0]), float(d.min() / (v[-1] - v[0]))]

    rows.append(dict(Y=Y, N=N, P=P, Cnar=round(Cnar, 4),
                     mu=float(np.sum(alpha >= a)),
                     l1B=round(float(np.abs(B).sum()), 3),
                     l1G1=round(float(sw1), 3),
                     rho=[round(v, 5) for v in rho],
                     Vr=[round(v, 5) for v in Vr],
                     Rr=[round(v, 5) for v in Rr],
                     full_frac=round(float(full.mean()), 4),
                     near_frac=round(float((np.abs(ln_I - kp) <= 2).mean()), 4),
                     lenI_mean=round(float(ln_I.mean()), 3), k_mean=round(float(kp.mean()), 3),
                     collapse=round(float(psi_kc0.sum()), 4),
                     collapse_full=round(float(psi_kc0[full].sum()), 4),
                     ideal=round(float(ideal.sum()), 4),
                     B_full=round(float(B[full].sum()), 4),
                     gaps=gaps))

json.dump(rows, open(out, "w"))
print(out, "rows", len(rows), "N", rows[0]["N"], "P", rows[0]["P"],
      "rho1..4", rows[0]["rho"][:4], "full_frac", rows[0]["full_frac"])
