#!/usr/bin/env python3
"""h213: rho(H) = Var(window mean of V')/Var(V') and the autocorrelation, repaired.
Random window starts (no grid), exact minimiser, exact per-Y thresholds, SE quoted.
Nested windows: one run of length Hmax per start gives every H <= Hmax from its prefixes.
Usage: rho.py Y X m Hmax seed out.json"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

Yc, X, m, Hmax, seed, out = (int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]),
                             int(sys.argv[4]), int(sys.argv[5]), sys.argv[6])
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
starts = rng.integers(Yc, int(Yc * 1.1), size=m)

runs = np.empty((m, Hmax))
for i, Y0 in enumerate(starts):
    for t in range(Hmax):
        s, _, _, _, _ = core.stats(int(Y0) + t, xs, x2)
        runs[i, t] = s["V"]

Y13 = Yc ** (1 / 3)
u = starts.astype(float) ** (1 / 3.0)            # the trend across starts, as in rand.py


def detrend_over_starts(y):
    return y - np.poly1d(np.polyfit(u, y, 1))(y * 0 + u)


# Var(V') itself: the pointwise variance, from the first column of every run (independent starts)
V0 = runs[:, 0]
varV = float(detrend_over_starts(V0).var(ddof=1))

rows = []
for frac in (0.346, 0.5, 0.87, 1.0, 1.4, 2.0):
    H = max(1, int(round(frac * Y13)))
    if H > Hmax:
        continue
    wm = runs[:, :H].mean(axis=1)
    varw = float(detrend_over_starts(wm).var(ddof=1))
    rho = varw / varV
    rows.append(dict(frac=frac, H=H, rho=round(rho, 4),
                     se_rho=round(rho * math.sqrt(2.0 / (m - 1)) * math.sqrt(2), 4)))

# Autocorrelation of V'.  Subtracting each run's OWN mean biases the sample acf downward by
# ~(1/Hmax)(1 + 2 sum_d rho_d), which for Hmax = 940 and a correlation length ~200 is ~0.2 and
# shows up as a spurious negative plateau.  Use the global trend-adjusted mean instead.
maxlag = min(Hmax - 1, int(3 * Y13))
uall = (starts[:, None].astype(float) + np.arange(Hmax)[None, :]) ** (1 / 3.0)
cf = np.polyfit(uall.ravel(), runs.ravel(), 1)
cen = runs - np.poly1d(cf)(uall)
cen_own = runs - runs.mean(axis=1, keepdims=True)
num_own = np.array([float((cen_own[:, : Hmax - d] * cen_own[:, d:]).sum())
                    for d in range(maxlag + 1)])
acf_own = num_own / num_own[0]
num = np.zeros(maxlag + 1)
den = float((cen ** 2).sum())
for d in range(maxlag + 1):
    num[d] = float((cen[:, : Hmax - d] * cen[:, d:]).sum())
acf = num / num[0]
first_zero = next((d for d in range(1, maxlag + 1) if acf[d] <= 0), None)
first_zero_own = next((d for d in range(1, maxlag + 1) if acf_own[d] <= 0), None)
np.save(out.replace('.json', '_runs.npy'), runs)
np.save(out.replace('.json', '_starts.npy'), starts)

res = dict(Y=Yc, X=X, m=int(m), Hmax=Hmax, seed=seed, Y13=round(Y13, 2),
           mu=round(float(runs.mean()), 3), varV_pointwise=round(varV, 3),
           v_pointwise=round(varV / float(runs.mean()), 5),
           rho=rows, acf1=round(float(acf[1]), 4),
           acf_at_cprimeY13=round(float(acf[min(maxlag, int(0.692543 * Y13))]), 4),
           first_zero=first_zero, first_zero_over_cprimeY13=(
               round(first_zero / (0.692543 * Y13), 3) if first_zero else None),
           first_zero_own_mean=first_zero_own,
           acf_own_plateau=round(float(np.mean(acf_own[int(1.5 * Y13):maxlag])), 4),
           acf_own_sample={str(d): round(float(acf_own[d]), 4)
                           for d in (1, 100, 200, 300, 400, 600) if d <= maxlag},
           acf_sample={str(d): round(float(acf[d]), 4)
                       for d in (1, 10, 50, 100, 200, 300, 400, 600, 900) if d <= maxlag})
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
