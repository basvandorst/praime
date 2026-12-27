"""Does the geometric-sum picture w_{m,k}(j)=sum_{x in I}e(-mjx/k) govern the passage sums?
If yes, k|m forces |w|=|I| (full weight, no cancellation) and T_m must spike. P4 says it does not."""
import sys, os, json, math
import numpy as np
_D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _D)
from xlevel import xlevel

Y = 11254105860
d = xlevel(Y, 1.0)
inv = d['inv']; u = d['u']; kk = d['k']
order = np.argsort(inv, kind='stable')
inv_s = inv[order]; u_s = u[order]
bounds = np.searchsorted(inv_s, np.arange(d['npass'] + 1))
jj = None
# recover j per passage from the key ordering already in xlevel: rebuild from k and B index
# (xlevel stores k; j is needed, so recompute from the uniq key)
rows = []
for m in (1, 2, 3, 4, 5, 7, 8, 11, 16, 20):
    tot_true = 0.0; tot_geo = 0.0; nsel = 0; worst = 0.0
    for p in range(d['npass']):
        if not d['narrow_pass'][p]:
            continue
        a, b = bounds[p], bounds[p + 1]
        L = b - a
        if L < 4:
            continue
        up = u_s[a:b]
        ph = 2 * np.pi * m * up
        true = math.hypot(np.cos(ph).sum(), np.sin(ph).sum())
        # geometric-sum prediction: |w| from the linear-in-x model, slope = mean step of u
        du = np.diff(up)
        du = du - np.round(du)
        s = float(np.median(du))           # the model's per-step phase advance
        t = m * s
        t -= round(t)
        geo = L if abs(t) < 1e-12 else abs(math.sin(math.pi * m * s * L) / math.sin(math.pi * m * s))
        tot_true += true; tot_geo += min(geo, L); nsel += 1
        worst = max(worst, abs(true - min(geo, L)))
    rows.append(dict(m=m, npass_used=nsel, sum_true=tot_true, sum_geo=tot_geo,
                     ratio=tot_true / tot_geo, worst_abs=worst))
    print('m=%2d  passages=%4d  sum|true|=%9.1f  sum|geometric model|=%9.1f  ratio=%.4f  worst=%7.2f'
          % (m, nsel, tot_true, tot_geo, tot_true / tot_geo, worst), flush=True)
json.dump(rows, open('mech.json', 'w'), indent=1)
