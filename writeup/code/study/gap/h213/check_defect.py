#!/usr/bin/env python3
"""h213 P1: validate core.minim against h210/safe.py, and price the capped minimiser's bias.
Usage: check_defect.py out.json"""
import sys, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h210')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
from safe import best_exact            # h210's reference implementation, unchanged
import core

res = []
for Y, X, tag in [(10**8, 5000, 'top octave 1e8'), (10**9, 15811, 'top octave 1e9'),
                  (10**10, 50000, 'top octave 1e10'), (10**8, 3600, 'legacy 3600 @1e8')]:
    xs, x2 = core.block(X)
    xf = xs.astype(np.float64)
    # h210's reference
    ind_s, a_s, g_s, al_s, nrep_s, wmax_s = best_exact(Y, xf)
    # mine (integer-exact, k returned)
    a_m, k_m, g_m, al_m, nrep_m, wmax_m = core.minim(Y, xs, x2)
    ind_m = (al_m >= a_m)
    # capped
    a_c, k_c, g_c, al_c, W = core.minim_capped(Y, xs, x2, X)
    ind_c = (al_c >= a_c)
    dis = np.nonzero(ind_c != ind_m)[0]
    over = int(np.sum(ind_c[dis] > ind_m[dis]))
    res.append(dict(
        tag=tag, Y=Y, X=X, ncols=int(xs.size), W_capped=int(W),
        wmax_exact=int(wmax_m), n_extended=int(nrep_m),
        # agreement with h210's safe.py
        max_a_diff_vs_safe=float(np.abs(a_s - a_m).max()),
        n_ind_diff_vs_safe=int(np.sum(ind_s != ind_m)),
        # the capped bias
        V_exact=int(ind_m.sum()), V_capped=int(ind_c.sum()),
        dV=int(ind_c.sum() - ind_m.sum()),
        dV_pct=round(100.0 * (int(ind_c.sum()) - int(ind_m.sum())) / int(ind_m.sum()), 3),
        n_cols_a_differ=int(np.sum(np.abs(a_c - a_m) > 1e-12)),
        max_a_diff_capped=float(np.abs(a_c - a_m).max()),
        n_ind_differ=int(dis.size), frac_overcount=(round(over / dis.size, 4) if dis.size else None),
        k_max_exact=int(k_m.max()), n_k_above_W=int(np.sum(k_m > W)),
    ))
    print(json.dumps(res[-1], indent=1))
json.dump(res, open(sys.argv[1], 'w'), indent=1)
