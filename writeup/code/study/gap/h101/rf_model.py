# gapH101 (loop 697): the shift-averaged edge indicator f_lambda(phi) = E_{theta, s} F(phi, theta; lambda, s) and its
# autocorrelation R_f(c) = int f(phi) f(phi + c) dphi - P^2 (the lockstep-lemma covariance of a near-resonant pure pair
# whose two directions share lambda, at depth-phase lag c).  Also the s-resolved variance E_s Var_phi(f_{lambda,s}).
import json, numpy as np
NG = 96
phi = (np.arange(NG) + 0.5) / NG; PHI, THT = np.meshgrid(phi, phi, indexing="ij")
def indicator(l, sv):
    first = np.zeros_like(PHI, bool); edge = np.zeros_like(PHI, bool)
    for m in range(int(l / 4 + 6) + 1):
        W = 2 * np.sqrt(2 * (m + PHI) / l); d = np.abs(((THT + m * sv) + 0.5) % 1.0 - 0.5)
        ne = d < W / 2; two = (1 - d) < W / 2
        edge |= ne & ~first & two; first |= ne
        if first.all(): break
    return edge.astype(float)
rng = np.random.default_rng(3)
out = {}
for lam in [0.5, 1.0, 2.0, 3.0, 5.0]:
    ss = rng.random(300)
    f = np.zeros(NG); var_s = 0.0; P_s = []
    for sv in ss:
        F = indicator(lam, sv); fs = F.mean(axis=1)  # average over theta -> function of phi
        f += fs / len(ss); var_s += fs.var() / len(ss); P_s.append(F.mean())
    P = f.mean()
    Rf = np.array([np.mean(f * np.roll(f, k)) - P ** 2 for k in range(NG)])
    out[str(lam)] = dict(P=float(P), Var_phi_f=float(Rf[0]), Rf_lags_0_to_1_step_1_8=[float(Rf[k]) for k in range(0, NG, NG // 8)],
                         mean_abs_Rf=float(np.mean(np.abs(Rf))), E_s_Var_phi_f_s=float(var_s), P_times_1mP=float(P * (1 - P)),
                         f_profile_8=[float(v) for v in f[::NG // 8]])
    print(lam, json.dumps({k: (np.round(v, 4).tolist() if isinstance(v, list) else round(v, 4)) for k, v in out[str(lam)].items()}))
json.dump(out, open('rf_model.json', 'w'), indent=1)
