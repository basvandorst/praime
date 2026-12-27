import os, sys, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from xl import xlevel

def one(Y):
    d = xlevel(Y)
    nar = d['narrow_pass']; X = d['X']
    P = int(nar.sum()); Nn = int(d['cnt'][nar].sum())
    lmean = Nn / P
    # P3: curvature across a passage at m = 1:  |f''| l^2 = 2 gamma * cnt^2
    gam = Y / d['xc'][nar] ** 3
    curv = 2.0 * gam * d['cnt'][nar] ** 2
    # P5: minimum spacing of u mod 1 over narrow x
    u = np.mod(d['u'][d['narrow_x']], 1.0)
    us = np.sort(u)
    gaps = np.diff(us)
    gaps = gaps[gaps > 0]
    dmin = float(gaps.min())
    return dict(Y=Y, X=X, P=P, Nnarrow=Nn, l_mean=lmean,
                P_over_Y13=P / Y ** (1 / 3), l_over_Y16=lmean / Y ** (1 / 6),
                curv_median=float(np.median(curv)), curv_max=float(curv.max()),
                curv_med_over_pred=float(np.median(curv)) / (12.5 * Y ** (-1 / 6)),
                dmin=dmin, dinv_over_N=1.0 / (dmin * Nn), dinv_over_N2=1.0 / (dmin * Nn ** 2))

res = [one(Y) for Y in (10**8, 10**9, 10**10)]
for a, b in zip(res, res[1:]):
    a['exp_P_to_next'] = math.log(b['P'] / a['P']) / math.log(b['Y'] / a['Y'])
    a['exp_l_to_next'] = math.log(b['l_mean'] / a['l_mean']) / math.log(b['Y'] / a['Y'])
print(json.dumps(res, indent=1))
json.dump(res, open('sct.json', 'w'), indent=1)
