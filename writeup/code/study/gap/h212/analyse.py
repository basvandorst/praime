#!/usr/bin/env python3
"""h212: aggregate the harmonic measurements.
The accounting that matters: the Vaaler/Erdos-Turan truncation of the sawtooth over the narrow POINT set
    |C_nar| <= N/(R+1) + sum_{r=1}^R (1/(pi r) + 1/(R+1)) |W_r|
needs (i) R >> N/mu before its first term is o(mu), and (ii) max_{r<=R}|W_r| = o(mu/ln R).
So report |W_r|/mu (not |W_r|/N), the ratio N/mu against K_0, and the best bound the route gives.
Usage: analyse.py out.json  label=file.json ..."""
import sys, json, math
import numpy as np

out = sys.argv[1]
res = {}
for arg in sys.argv[2:]:
    lab, fn = arg.split("=")
    rows = json.load(open(fn))
    Y = np.array([r["Y"] for r in rows], float)
    N = np.array([r["N"] for r in rows], float)
    mu = np.array([r["mu"] for r in rows], float)
    P = np.array([r["P"] for r in rows], float)
    C = np.array([r["Cnar"] for r in rows], float)
    rho = np.array([r["rho"] for r in rows], float)          # |W_r|/N
    Vr = np.array([r["Vr"] for r in rows], float)            # |V_r|/N
    Rr = np.array([r["Rr"] for r in rows], float)            # h209 sec 9
    K0 = 1.1447 * Y ** (1 / 6)
    Wmu = rho * (N / mu)[:, None]                            # |W_r|/mu
    Vmu = Vr * (N / mu)[:, None]
    nR = len(rho[0])

    # the best the Vaaler route gives, with the MEASURED harmonics, optimised over R <= 4096
    best = []
    for i in range(len(rows)):
        b = min((N[i] / (R + 1) + sum((1 / (math.pi * r) + 1 / (R + 1)) * rho[i][min(r, nR) - 1] * N[i]
                                      for r in range(1, R + 1))) / mu[i]
                for R in (8, 16, 32, 64, 128, 512, 2048))
        best.append(b)

    res[lab] = dict(
        n=len(rows), Y0=int(Y[0]), N=float(N.mean()), mu=float(mu.mean()), P=float(P.mean()),
        N_over_mu=round(float((N / mu).mean()), 3), K0=round(float(K0.mean()), 3),
        N_over_mu_over_K0=round(float((N / mu / K0).mean()), 4),
        rms_C=round(float(np.sqrt((C ** 2).mean())), 3),
        rms_C_over_sqrtP=round(float(np.sqrt((C ** 2).mean()) / math.sqrt(P.mean())), 3),
        Wmu_mean=[round(v, 4) for v in Wmu.mean(axis=0)],
        Wmu_max=[round(v, 4) for v in Wmu.max(axis=0)],
        Wmu_mean_r2plus=round(float(Wmu[:, 1:].mean()), 4),
        Wmu_sup_all=round(float(Wmu.max()), 4),
        Rr_mean=[round(v, 4) for v in Rr.mean(axis=0)],
        Vmu_mean=[round(v, 4) for v in Vmu.mean(axis=0)],
        prop42_gap=round(float(np.abs(Vmu - Wmu).mean()), 4),
        vaaler_best_over_mu=round(float(np.mean(best)), 3),
        vaaler_best_max=round(float(np.max(best)), 3),
        full_frac=round(float(np.mean([r["full_frac"] for r in rows])), 4),
        near_frac=round(float(np.mean([r["near_frac"] for r in rows])), 4),
        lenI_over_k=round(float(np.mean([r["lenI_mean"] / r["k_mean"] for r in rows])), 3),
        corr_collapse_C=round(float(np.corrcoef([r["collapse"] for r in rows], C)[0, 1]), 3),
        rms_collapse=round(float(np.sqrt(np.mean([r["collapse"] ** 2 for r in rows]))), 3),
        corr_ideal_C=round(float(np.corrcoef([r["ideal"] for r in rows], C)[0, 1]), 3),
        rms_ideal=round(float(np.sqrt(np.mean([r["ideal"] ** 2 for r in rows]))), 3),
        gap_ratio_r=rows[0]["gaps"],
    )

json.dump(res, open(out, "w"), indent=1)
for lab, v in res.items():
    print(f"\n== {lab}  (n={v['n']}, Y0={v['Y0']})")
    print(f"   N={v['N']:.0f} mu={v['mu']:.1f} P={v['P']:.1f}  N/mu={v['N_over_mu']} K0={v['K0']} ratio={v['N_over_mu_over_K0']}")
    print(f"   rms C_nar={v['rms_C']} = {v['rms_C_over_sqrtP']} sqrt(P)")
    print(f"   |W_r|/mu mean r=1..8: {v['Wmu_mean'][:8]}")
    print(f"   |W_r|/mu max  r=1..8: {v['Wmu_max'][:8]}   sup over all r: {v['Wmu_sup_all']}")
    print(f"   mean over r>=2: {v['Wmu_mean_r2plus']}   Vaaler best bound /mu: {v['vaaler_best_over_mu']} (max {v['vaaler_best_max']})")
    print(f"   Prop4.2 gap |V-W|/mu: {v['prop42_gap']}   full_frac={v['full_frac']} near={v['near_frac']} |I|/k={v['lenI_over_k']}")
    print(f"   collapse: corr={v['corr_collapse_C']} rms={v['rms_collapse']} | ideal: corr={v['corr_ideal_C']} rms={v['rms_ideal']}")
