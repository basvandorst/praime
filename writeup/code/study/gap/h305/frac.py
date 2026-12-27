import os, sys, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from xl import xlevel

def one(Y):
    d = xlevel(Y); nar = d['narrow_pass']
    curv = 2.0 * (Y / d['xc'][nar] ** 3) * d['cnt'][nar] ** 2   # |f''| l^2 at m = 1
    out = dict(Y=Y, P=int(nar.sum()),
               med=float(np.median(curv)), med_x_Y16=float(np.median(curv) * Y ** (1 / 6)),
               mx=float(curv.max()))
    for m in (1, 4, 16, 64):
        out[f"frac_curv_gt1_m{m}"] = float((curv * m > 1).mean())
    # share of |N| carried by the curvature-active passages at m = 1
    cnt = d['cnt'][nar]
    out['xshare_curv_gt1_m1'] = float(cnt[curv > 1].sum() / cnt.sum())
    return out

res = [one(Y) for Y in (10**8, 10**9, 10**10, 10**12)]
print(json.dumps(res, indent=1))
json.dump(res, open('frac.json', 'w'), indent=1)
