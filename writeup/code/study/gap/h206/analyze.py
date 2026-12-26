"""h206: window means vs pointwise values in the real variable (P4), and the Sobolev
bound evaluated at the admissible window and optimised over H."""
import json
import math

import numpy as np

CP = 0.692543
Y0, X = 10**8, 5000
H1 = 0.346 * Y0 ** (1 / 3.0)
mu = CP * math.log(2) * Y0 ** (1 / 3.0)

S = np.load("S_long_1e8_5000.npy")
Hlong = 20 * H1
step = Hlong / (len(S) - 1)
S = S - S.mean()                      # the fluctuation (c' gamma^(1/3) is the asymptotic mean)
n = len(S)

out = {"step": step, "n": n, "sd_S": float(S.std()), "mu_block": mu}

# rho(H) = Var(window mean) / Var(S) in the REAL variable, for several window lengths
rows = []
for mult in [0.346, 0.5, 0.692, 1.0, 1.384, 2.0]:
    H = mult * Y0 ** (1 / 3.0)
    w = max(1, int(round(H / step)))
    k = n // w
    means = np.array([S[i * w:(i + 1) * w].mean() for i in range(k)])
    sups = np.array([np.abs(S[i * w:(i + 1) * w]).max() for i in range(k)])
    absm = np.array([np.abs(S[i * w:(i + 1) * w]).mean() for i in range(k)])
    rows.append(dict(H_over_Y13=mult, H=H, n_windows=k,
                     rho=float(means.var() / S.var()),
                     mean_sup_over_mean_abs=float(np.mean(sups / absm)),
                     max_sup_over_mean_abs=float(np.max(sups / absm)),
                     mean_abs_mean=float(absm.mean()), sup_mean=float(sups.mean())))
out["rho_real"] = rows

# autocorrelation of S at lags that are multiples of H1
ac = []
for lag_mult in [0.25, 0.5, 1.0, 2.0, 4.0]:
    L = int(round(lag_mult * H1 / step))
    a = S[:-L]
    b = S[L:]
    ac.append(dict(lag_over_H1=lag_mult, lag=L * step,
                   corr=float(np.corrcoef(a, b)[0, 1])))
out["autocorr"] = ac

# The Sobolev bound at the admissible window, from the fine run
fine = json.load(open("res_fine.json"))
sob = []
for o in fine:
    tv = o["crossings"]                       # total variation of the model count over the window
    mean_abs = o["S_mean_abs"]                # (1/H) int |S|
    sob.append(dict(label=o["label"], H=o["H"], sup=o["S_sup_abs"],
                    mean_abs=mean_abs, TV=tv, bound=mean_abs + tv,
                    bound_over_mu=(mean_abs + tv) / o["mu_block"],
                    TV_over_mu=tv / o["mu_block"],
                    crossings_per_unit_Y=tv / o["H"],
                    two_ln2=2 * math.log(2)))
out["sobolev"] = sob

# the exact constant: H_delta = delta*mu/(TV rate) = delta*c'*ln2*Y^(1/3)/(2 ln 2) = (c'/2) delta Y^(1/3)
out["constants"] = dict(c_prime_over_2=CP / 2, section247_constant=0.346,
                        truncation_window_over_Y13=1 / 1.1447,
                        ratio=(1 / 1.1447) / (CP / 2))
json.dump(out, open("analysis.json", "w"), indent=1)
print(json.dumps(out, indent=1))
