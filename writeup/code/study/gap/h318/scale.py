"""Derived scale check (unregistered): is d* set by 2 k d gamma ~ best?"""
import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from pl import perx
out = {}
for Y, dstar in ((10**8, 31), (10**9, 49), (10**10, 71), (195890440608, 109)):
    D = perx(Y)
    m = D['narrow'][D['pid']]
    x = D['x'][m].astype(np.float64); k = D['k'][D['pid'][m]].astype(np.float64)
    g = Y / x**3
    u = D['u'][m]
    alpha = (Y % D["x"][m]) / D["x"][m]
    best = np.mod(1.0 - alpha + u, 1.0)   # u = alpha - a, a = 1 - best
    bm = float(np.median(best)); gm = float(np.median(g)); km = float(np.median(k))
    out[str(Y)] = {'dstar': dstar, 'W': int(D['W']),
                   'med_best': bm, 'med_gamma13': gm**(1/3), 'best_over_g13': bm/gm**(1/3),
                   'med_k': km, 'k_over_gm13': km*gm**(1/3),
                   'shift_2kdg': 2*km*dstar*gm, 'shift_over_best': 2*km*dstar*gm/bm}
    print(Y, json.dumps(out[str(Y)]))
json.dump(out, open('scale.json','w'), indent=1)
