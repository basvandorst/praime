#!/usr/bin/env python3
"""h213: the repaired random-Y statistics of sections 247-252.
Usage: rand.py Y X n seed out.json [capped]"""
import sys, json, math
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

Yc, X, n, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
capped = len(sys.argv) > 6
xs, x2 = core.block(X)
rng = np.random.default_rng(seed)
Ys = rng.integers(Yc, int(Yc * 1.1), size=n)          # random Y, span 0.1 Y, never a grid

keys = ("V", "C", "S", "P", "l1B", "Cnar")
acc = {k: np.empty(n) for k in keys}
wmax = 0
for i, Y in enumerate(Ys):
    s, _, _, _, _ = core.stats(int(Y), xs, x2, capped_X=(X if capped else None))
    for k in keys:
        acc[k][i] = s[k]
    wmax = max(wmax, s["wmax"])

Y13 = Yc ** (1 / 3)
V, S = acc["V"], acc["S"]
mu = V.mean()
var = V.var(ddof=1)
v = var / mu
se_v = v * math.sqrt(2.0 / (n - 1))                    # independent samples
# The mean itself rises like Y^(1/3) across the span: over 0.1 Y that drift has sd
# ~0.0093 mu ~ 2.1 against sigma ~ 6.3, so the raw variance is inflated.  Detrend in Y^(1/3)
# (h210's rnd.py does this; the omission is a fourth estimator defect of the same family).
u = Ys.astype(float) ** (1 / 3.0)
Vdet = V - np.poly1d(np.polyfit(u, V, 1))(u)
var_det = float(Vdet.var(ddof=1))
v_det = var_det / mu
se_v_det = v_det * math.sqrt(2.0 / (n - 1))
drift_sd = float(np.std(np.poly1d(np.polyfit(u, V, 1))(u)))
sS = S.std(ddof=1)
cen = (S - S.mean())


def mom(p):
    return float((cen ** p).mean() / sS ** p)


res = dict(Y=Yc, X=X, n=n, seed=seed, capped=capped, Y13=round(Y13, 2), wmax=int(wmax),
           mu=round(float(mu), 3), se_mu=round(float(V.std(ddof=1) / math.sqrt(n)), 3),
           sigma=round(float(math.sqrt(var)), 4),
           v=round(float(v), 5), se_v=round(float(se_v), 5),
           v_det=round(float(v_det), 5), se_v_det=round(float(se_v_det), 5),
           drift_sd=round(drift_sd, 3),
           mu_over_Y13=round(float(mu) / Y13, 4),
           se_mu_over_Y13=round(float(V.std(ddof=1) / math.sqrt(n)) / Y13, 5),
           P=round(float(acc["P"].mean()), 2),
           l1B_over_mu=round(float(acc["l1B"].mean() / mu), 4),
           se_l1B_over_mu=round(float(acc["l1B"].std(ddof=1) / math.sqrt(n) / mu), 5),
           l1B_over_Y13=round(float(acc["l1B"].mean()) / Y13, 4),
           S_sigma=round(float(sS), 4), S_mean=round(float(S.mean()), 4),
           m4=round(mom(4), 3), m6=round(mom(6), 3), m8=round(mom(8), 3),
           Cnar_rms=round(float(math.sqrt((acc["Cnar"] ** 2).mean())), 4),
           Cnar_rms_over_sqrtP=round(float(math.sqrt((acc["Cnar"] ** 2).mean())
                                           / math.sqrt(acc["P"].mean())), 4),
           Cnar_max_over_mu=round(float(np.abs(acc["Cnar"]).max() / mu), 4),
           C_rms=round(float(math.sqrt((acc["C"] ** 2).mean())), 4),
           )
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
