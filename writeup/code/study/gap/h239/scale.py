#!/usr/bin/env python3
"""h239: the cost of the fixed-window route as a function of the cell scale c*K_0."""
import sys, math, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h239')
from route import B_of, walk_range, C, K0C

def cost(Y, c):
    A = math.isqrt(Y); B = B_of(Y); y13 = Y ** (1 / 3)
    x0 = B + 1; nwin = 0; tot = 0; mx = 0
    while x0 <= A:
        w = max(1, int(c * K0C * x0 / y13)); w = min(w, A - x0 + 1)
        t = np.arange(w, dtype=np.int64); xs = x0 + t
        cc = int(np.count_nonzero((Y // xs) != ((Y * (x0 - t)) // (x0 * x0))))
        nwin += 1; tot += cc; mx = max(mx, cc); x0 += w
    return nwin, tot, mx

out = {}
for Y in (10 ** 10, 10 ** 12):
    A = math.isqrt(Y); B = B_of(Y)
    V, _ = walk_range(Y, B, A)
    nrm = Y ** (1 / 3) * math.log(A / B)
    rows = []
    for c in (0.25, 0.5, 0.75, 0.88, 1.0, 1.5, 2.0, 3.0):
        nw, tc, mx = cost(Y, c)
        rows.append(dict(c=c, nwin=nw, corr=tc, cmax=mx, nwin_n=nw / nrm, corr_n=tc / nrm,
                         total_n=(nw + tc) / nrm, over_V=(nw + tc) / V,
                         corr_share=tc / (nw + tc), cmax_over_w=mx / max(1, c * K0C * A / Y ** (1 / 3))))
        print('Y=%.0e c=%.2f nwin=%6d corr=%7d cmax=%4d  total/norm=%.4f  total/V=%.3f  '
              'corr share=%.3f  cmax/w_top=%.3f'
              % (Y, c, nw, tc, mx, rows[-1]['total_n'], rows[-1]['over_V'],
                 rows[-1]['corr_share'], rows[-1]['cmax_over_w']), flush=True)
    out[str(Y)] = {'V_top': V, 'rows': rows}
json.dump(out, open('/home/bas/praime/writeup/code/study/gap/h239/scale.json', 'w'), indent=1)
