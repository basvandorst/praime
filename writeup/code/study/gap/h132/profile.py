#!/usr/bin/env python3
"""gapH132 (loop 865): measured profile V(m^2 + j) around perfect squares, per x-octave and for the top interval.
usage: profile.py m0 nm jmax jstep out.json
Band fixed per square: z = round(Y^(1/3)), A = isqrt(Y) at Y = m^2.
Output per square: V(j) for j in [-jmax, jmax] step jstep; per-octave counts N_k(j), k = floor(log2(x/z)); top interval
[A - 3 sqrt A, A] count; baseline over 150 <= |j| <= jmax.
"""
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

m0, nm, jmax, jstep = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
out = sys.argv[5]
js = list(range(-jmax, jmax + 1, jstep))
if 0 not in js: js.append(0); js.sort()
res = []
t0 = time.time()
for m in range(m0, m0 + nm):
    Y = m * m; z = int(round(Y ** (1 / 3))); A = math.isqrt(Y)
    K = int(math.floor(math.log2(A / z))) + 1
    top_lo = A - 3 * math.isqrt(A)
    V = []; octs = []; tops = []
    for j in js:
        xs = hull_xs(Y + j, z, A)
        V.append(len(xs))
        k = np.floor(np.log2(xs / z)).astype(int)
        octs.append(np.bincount(np.clip(k, 0, K - 1), minlength=K).tolist())
        tops.append(int((xs >= top_lo).sum()))
    res.append(dict(m=m, Y=Y, z=z, A=A, K=K, top_lo=top_lo, js=js, V=V, octs=octs, tops=tops))
    print(m, "V(0)=", V[js.index(0)], "t=%.0f" % (time.time() - t0), flush=True)
json.dump(res, open(out, "w"))
