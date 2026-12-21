#!/usr/bin/env python3
"""Nested families anchored at y0: windows [y0+1, y0+2^j], j = j0..j1. Smoothness of e across j
(rms of residual of a linear fit in j, in % of mean e). Origin = y0 = 0."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from origin2 import measure, singular_tail

j0, j1 = int(sys.argv[1]), int(sys.argv[2])
anchors = [0] + [int(a) for a in sys.argv[3:]]
tails = {}
for j in range(j0, j1 + 1):
    x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
    tails[j] = (hs, singular_tail(hs, max(int(math.sqrt(H)) + 1, 200)))
for y0 in anchors:
    es = []
    for j in range(j0, j1 + 1):
        hs, S = tails[j]
        e, se, D = measure(y0, 1 << j, S, hs)
        es.append(e)
    es = np.array(es); js = np.arange(j0, j1 + 1)
    c = np.polyfit(js, es, 1); res = es - np.polyval(c, js)
    print(f"y0={y0:<12d} e: " + ' '.join(f'{v:.4f}' for v in es) + f"   rms {100*res.std(ddof=2)/es.mean():.2f} %  slope/e {c[0]/es.mean():+.3f}", flush=True)
