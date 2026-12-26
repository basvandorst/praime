#!/usr/bin/env python3
"""h196 loop 1207: distribution of |S_1|^2 / q^d at d = n and growth of max|S_1| with n - d."""
import sys, json, math, time
import numpy as np
from collections import Counter
sys.path.insert(0, '.')
from sweep import run

def s1_all(p, n2, d, mmax=3):
    hist, L = run(p, n2, d, mmax)
    k = mmax - 2
    N2 = hist.reshape(-1, p, p ** k).sum(axis=2) if k > 0 else hist.reshape(-1, p)
    roots = np.exp(-2j * np.pi * np.arange(p) / p)
    S1 = N2 @ roots
    return S1, N2

out = {}
for p, n2, d in [(3, 10, 5), (3, 12, 6), (5, 8, 4), (3, 12, 5), (3, 12, 4), (3, 14, 5), (3, 16, 7), (3, 16, 6),
                 (5, 12, 5), (5, 12, 4), (5, 10, 3), (2, 20, 6), (2, 20, 9)]:
    t0 = time.time()
    S1, N2 = s1_all(p, n2, d)
    a2 = np.abs(S1) ** 2 / p ** d
    c = Counter(np.round(a2, 6))
    top = sorted(c.items(), key=lambda kv: -kv[1])[:8]
    mx = float(np.sqrt(a2.max()))
    key = f'p{p}_2n{n2}_d{d}'
    out[key] = dict(max_over_sqrt=mx, nclasses=len(S1), dist_top=[(float(v), int(cn)) for v, cn in top],
                    frac_ge_2=float((np.sqrt(a2) >= 2).mean()), frac_ge_3=float((np.sqrt(a2) >= 3).mean()),
                    gauss=math.sqrt(math.log(len(S1))), secs=round(time.time() - t0, 1))
    print(key, f"max|S1|/sqrt(q^d)={mx:.3f}  gauss~{math.sqrt(math.log(len(S1))):.2f}  frac>=2: {out[key]['frac_ge_2']:.4f} frac>=3: {out[key]['frac_ge_3']:.5f}",
          "dist(|S1|^2/q^d: count):", top, f"{out[key]['secs']}s", flush=True)
json.dump(out, open('sweep2.json', 'w'), indent=1)
