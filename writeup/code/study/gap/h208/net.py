"""h208 P3/P4/P6: the net increment, the correlation length, and the constant C in |net| <= C sqrt(h).

a_x is frozen over the whole range (h208 pairing.py: |da| = 2.3e-5 against the gap 1-a = 0.030),
verified here against the exact k-minimisation at sample points. With a_x frozen,
Vmod(Y) = sum_x 1[{Y/x} >= a_x] is one vectorised pass per Y.
"""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206")
from real_window import indicators, K0C, CP

def series(Y0, X, M):
    """Vmod and S = Vmod - sum c' gamma^(1/3) at integer Y in [Y0, Y0+M)."""
    x = np.arange(X + 1, 2 * X + 1, dtype=np.float64)
    wmax = int(math.ceil(3 * K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0)))
    Ymid = Y0 + M // 2
    _, a, g, _ = indicators(Ymid, x, wmax)
    rho_sum = float((CP * (Ymid / x**3) ** (1 / 3.0)).sum())
    V = np.empty(M, dtype=np.int32)
    chunk = 4000
    for s in range(0, M, chunk):
        e = min(M, s + chunk)
        Ys = (Y0 + np.arange(s, e, dtype=np.float64))[:, None]
        V[s:e] = (np.mod(Ys / x[None, :], 1.0) >= a[None, :]).sum(axis=1)
    # verification: exact (k-minimised, unfrozen) count at 20 sample points
    errs = []
    for j in np.linspace(0, M - 1, 20).astype(int):
        ind, _, _, _ = indicators(Y0 + int(j), x, wmax)
        errs.append(int(ind.sum()) - int(V[j]))
    return V, rho_sum, dict(wmax=wmax, verify_max_abs_err=int(np.abs(errs).max()),
                            verify_mean_abs_err=float(np.abs(errs).mean()), verify_errs=errs)

def analyse(V, rho_sum, Y0, X, M, Hs):
    S = V.astype(np.float64) - rho_sum
    Sc = S - S.mean()
    out = dict(Y0=Y0, X=X, M=M, Y13=Y0 ** (1 / 3.0), mu=float(CP * math.log(2) * Y0 ** (1 / 3.0)),
               rho_sum=rho_sum, V_mean=float(V.mean()), S_mean=float(S.mean()),
               sigma=float(Sc.std()), S_sup=float(np.abs(Sc).max()),
               L_pred=CP * Y0 ** (1 / 3.0))
    acf = {}
    for lag in [1, 10, 50, 100, 160, 232, 321, 406, 650, 928, 1856, 3000]:
        if lag < M // 2:
            acf[str(lag)] = float(np.corrcoef(Sc[:-lag], Sc[lag:])[0, 1])
    out["acf"] = acf
    L = CP * Y0 ** (1 / 3.0)
    out["acf_pred_1_minus_h_over_L"] = {k: max(0.0, 1 - int(k) / L) for k in acf}
    tab = {}
    for f in Hs:
        H = int(round(f * Y0 ** (1 / 3.0)))
        if H >= M - 10:
            continue
        net = V[H:].astype(np.float64) - V[:-H].astype(np.float64)
        hln2 = H * math.log(2)
        # rho(H): variance of the box mean over windows of length H, against Var(S)
        k = np.ones(H) / H
        mu_w = np.convolve(Sc, k, mode="valid")
        rho = float(mu_w.var() / Sc.var())
        if H <= L:
            rho_pred = 1 - H / (3 * L)
        else:
            rho_pred = L / H - L * L / (3 * H * H)
        tab[f"{f}"] = dict(
            H=H, n_windows=len(net), H_ln2=hln2, sqrt_H_ln2=math.sqrt(hln2),
            net_mean=float(net.mean()), net_sd=float(net.std()),
            net_sd_over_sqrt2Hln2=float(net.std() / math.sqrt(2 * hln2)),
            mean_abs_net_over_sqrt=float(np.abs(net).mean() / math.sqrt(hln2)),
            max_abs_net=float(np.abs(net).max()),
            C_emp=float(np.abs(net).max() / math.sqrt(hln2)),
            net_over_Hln2=float(np.abs(net).mean() / hln2),
            rho=rho, rho_pred=rho_pred,
        )
    out["windows"] = tab
    return out, S

if __name__ == "__main__":
    res = []
    for Y0, X, M in [(10**8, 5000, 40000), (10**8, 3600, 40000), (10**9, 15811, 20000)]:
        V, rs, ver = series(Y0, X, M)
        o, S = analyse(V, rs, Y0, X, M, [0.346, 0.5, 0.6925, 0.874, 1.4, 2.0, 4.0, 10.0, 25.0])
        o["verify"] = ver
        res.append(o)
        np.save(f"V_{Y0}_{X}.npy", V)
        print(json.dumps(o, indent=1))
    json.dump(res, open("net.json", "w"), indent=1)
