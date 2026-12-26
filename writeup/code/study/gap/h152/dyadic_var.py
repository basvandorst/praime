#!/usr/bin/env python3
"""h152: variance of V over random Y in a dyadic block versus a window. Usage: dyadic_var.py Y0 nsamp"""
import sys, json, math, time
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h150')
from common import hull_edges, BETA
Y0 = int(float(sys.argv[1])); n = int(sys.argv[2]); rng = np.random.default_rng(152)
t0 = time.time()
Ys = rng.integers(Y0, 2 * Y0, size=n)
V = np.array([len(hull_edges(int(Y))[0]) for Y in Ys], float)
# window: random Y in [Y0, Y0 + 2e2 sqrt Y0]  (H = 100)
Yw = rng.integers(Y0, Y0 + int(200 * math.sqrt(Y0)), size=n // 2)
Vw = np.array([len(hull_edges(int(Y))[0]) for Y in Yw], float)
T2 = Y0 ** (1 / 3); ell = math.log(Y0 ** 0.5 / Y0 ** BETA)
# mean law mu(Y) = c' Y^(1/3) ell varies across the dyadic block: remove the smooth mean by regressing on Y^(1/3)
c = np.polyfit(Ys ** (1 / 3), V, 1); resid = V - np.polyval(c, Ys ** (1 / 3))
out = dict(Y0=Y0, n=n, varV_dyadic_raw=V.var(), varV_dyadic_detrended=resid.var(), meanV=V.mean(), slope_per_Y13=float(c[0]),
           varV_window=Vw.var(), meanVw=Vw.mean(), window_law_0096=0.096 * T2 * ell * ell, T2=T2, ell=ell,
           ratio_dyadic_over_window=resid.var() / Vw.var(), seconds=time.time() - t0)
print(json.dumps(out, indent=1))
json.dump(out, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH152/dyadic_%d.json' % Y0, 'w'), indent=1)
