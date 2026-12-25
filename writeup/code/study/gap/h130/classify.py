#!/usr/bin/env python3
"""gapH130: classify each hit (x | m, band): did x stay a vertex, how many other vertices appeared/disappeared, where."""
import sys, json, math, time
import numpy as np
from collections import Counter
Y0 = int(float(sys.argv[1])); nY = int(sys.argv[2])
z = int(round(Y0 ** (1 / 3))); A = math.isqrt(Y0)
xs = np.arange(z + 1, A + 1, dtype=np.int64); xl = xs.tolist()
def hull(b):
    H = []; bl = b.tolist()
    for i in range(len(xl)):
        x, y = xl[i], bl[i]
        while len(H) >= 2:
            (x1, y1), (x2, y2) = H[-2], H[-1]
            if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) <= 0: H.pop()
            else: break
        H.append((x, y))
    return H
def bdiv(m):
    out = set()
    for d in range(1, math.isqrt(m) + 1):
        if m % d == 0:
            for e in (d, m // d):
                if z < e <= A: out.add(e)
    return sorted(out)
b = Y0 // xs + 1
H = hull(b); verts = set(x for x, _ in H)
cls = Counter(); onc = 0; tot = 0; dist_new = []; rows = []
for m in range(Y0 + 1, Y0 + nY + 1):
    for x in bdiv(m):
        i = x - (z + 1)
        tot += 1
        # is b+(x) on the curve x*y = m (= Y+1)? b[i] == m // x
        onc += int(b[i] * x == m)
        wasv = x in verts
        b[i] += 1
        H = hull(b); nv = set(xx for xx, _ in H)
        stayed = x in nv
        gained = nv - verts - {x}; lost = verts - nv - {x}
        ch = len(nv) - len(verts)
        cls[(int(wasv), int(stayed), len(gained), len(lost))] += 1
        for g in gained: dist_new.append((g - x) / x)
        rows.append((m, x, ch, int(stayed), len(gained), len(lost)))
        verts = nv
res = dict(Y0=Y0, nY=nY, hits=tot, on_curve=onc,
           classes={str(k): v for k, v in sorted(cls.items(), key=lambda t: -t[1])},
           dist_new_rel_x=dict(mean_abs=float(np.mean(np.abs(dist_new))) if dist_new else None,
                               q50=float(np.quantile(np.abs(dist_new), .5)) if dist_new else None,
                               q90=float(np.quantile(np.abs(dist_new), .9)) if dist_new else None,
                               frac_right=float(np.mean(np.array(dist_new) > 0)) if dist_new else None))
json.dump(dict(res, rows=rows), open(f"class_{Y0}.json", "w"))
print(json.dumps(res, indent=1))
