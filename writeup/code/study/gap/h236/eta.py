#!/usr/bin/env python3
"""h236: the n-side of the box as a function of band position eta (x ~ Y^eta).
The n-range over a block [X,2X] is ~ 3Y/(4X^2) ~ Y^(1-2eta): O(1) at the top, long below it.
Usage: eta.py Y nY seed out.json
"""
import sys, math, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core
import box as B

Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rng = np.random.default_rng(seed)
Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
rows = []
for eta in (0.50, 0.46, 0.42, 0.38):
    X = int(Yc ** eta) if eta < 0.5 else int(math.isqrt(Yc) // 2)
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); x2 = xs * xs
    dn, P, fpp, det = [], [], [], []
    for Y in Ys.tolist():
        r = B.one(Y, xs, x2)
        if r is None:
            continue
        dn.append(r['dn']); P.append(r['P']); fpp.append(r['Fpp_med']); det.append(r['det_med'])
    dn = np.array(dn, float); P = np.array(P, float)
    pred = 0.75 * Yc / X ** 2
    rows.append(dict(eta=eta, X=X, dn_med=float(np.median(dn)), dn_max=float(dn.max()),
                     dn_se=float(dn.std(ddof=1) / math.sqrt(dn.size)), n_pred=float(pred),
                     P_med=float(np.median(P)), Fpp_med=float(np.median(fpp))))
    print(f"eta={eta:.2f} X={X:8d}  distinct n: median={np.median(dn):7.2f} +-{rows[-1]['dn_se']:.2f} "
          f"max={dn.max():5.0f}  (3Y/4X^2 = {pred:8.2f})   P={np.median(P):7.0f}  |F''|={np.median(fpp):8.2f}")
json.dump(dict(Yc=Yc, rows=rows), open(out, 'w'))
