#!/usr/bin/env python3
"""gapH132 (loop 865): profile V(g^2 r + j) for squarefree r near Y = 1e8 (ng values of g), band fixed per Y0 = g^2 r.
usage: gsq_profile.py r ng jmax jstep out.json"""
import sys, json, math, time
import numpy as np

def hull_xs(Y, z, A):
    a = np.arange(z + 1, A + 1, dtype=np.int64)
    b = (Y // a) + 1
    hull = []
    for p in zip(a.tolist(), b.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            if (q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0]) <= 0: hull.pop()
            else: break
        hull.append(p)
    return np.array([x for x, _ in hull], dtype=np.int64)

r, ng, jmax, jstep, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
g0 = int(math.sqrt(1e8 / r))
js = list(range(-jmax, jmax + 1, jstep))
if 0 not in js: js.append(0); js.sort()
res = []; t0 = time.time()
for g in range(g0, g0 + ng):
    Y = g * g * r; z = int(round(Y ** (1 / 3))); A = math.isqrt(Y)
    V = [len(hull_xs(Y + j, z, A)) for j in js]
    res.append(dict(g=g, r=r, Y=Y, z=z, A=A, js=js, V=V))
    print(g, V[js.index(0)], "t=%.0f" % (time.time() - t0), flush=True)
json.dump(res, open(out, "w"))
