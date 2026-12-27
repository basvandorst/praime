import os, sys, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from xl import xlevel
from harm import tm

Y = 10**12
M, Mint = 600, 64
d = xlevel(Y)
nar = d['narrow_pass']; X = d['X']
P = int(nar.sum()); u = d['u'][d['narrow_x']]; N = u.size
gam = Y / d['xc'][nar] ** 3
curv = 2.0 * gam * d['cnt'][nar] ** 2
us = np.sort(np.mod(u, 1.0)); g = np.diff(us); g = g[g > 0]
dmin = float(g.min()); dinv = 1.0 / dmin
T = tm(u, M)
S2 = float((T ** 2).sum())
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
I = tm((Y % xs) / xs, Mint)
ms = np.arange(1, Mint + 1)
rat = I / (np.sqrt(ms) * Y ** 0.25)
out = dict(Y=Y, N=N, P=P, l_mean=N / P,
           H1_P_over_Y13=P / Y ** (1 / 3),
           H2_curv_median=float(np.median(curv)),
           H2_curv_max=float(curv.max()),
           H3_I_med_ratio=float(np.median(rat)),
           I_exp_in_m=float(np.polyfit(np.log(ms), np.log(I), 1)[0]),
           I_1_over_Y14=float(I[0] / Y ** 0.25),
           H4_dinv_over_N=dinv / N, dinv_over_N2=dinv / N ** 2,
           H5_R_diag=S2 / (M * N),
           LS_loss=(M + dinv) * N / S2,
           frac_gaps_below_1overM=float((g < 1.0 / M).mean()),
           M_used=M)
out['verdict'] = dict(
    H1=0.25 <= out['H1_P_over_Y13'] <= 0.70,
    H2=out['H2_curv_median'] < 0.5,
    H3=0.10 <= out['H3_I_med_ratio'] <= 4.0,
    H4=out['H4_dinv_over_N'] >= 3,
    H5=0.7 <= out['H5_R_diag'] <= 1.4)
print(json.dumps(out, indent=1))
json.dump(out, open('heldout.json', 'w'), indent=1)
