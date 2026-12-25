"""gapH129 Lemma A: locality of the vertex property, and edge-length statistics.
Global lower hull of b+(x) = (x, Y//x + 1), z < x <= A.  Strict vertices (monotone chain, collinear popped).
"""
import math, sys, json, random
import numpy as np

def band(Y):
    z = int(round(Y ** (1 / 3)))
    while z ** 3 > Y: z -= 1
    while (z + 1) ** 3 <= Y: z += 1
    return z, math.isqrt(Y)

def lower_hull(xs, ys):
    H = []
    for x, y in zip(xs, ys):
        while len(H) >= 2:
            (x1, y1), (x2, y2) = H[-2], H[-1]
            if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) <= 0: H.pop()
            else: break
        H.append((x, y))
    return H

def global_vertices(Y):
    z, A = band(Y)
    xs = list(range(z + 1, A + 1)); ys = [Y // x + 1 for x in xs]
    H = lower_hull(xs, ys)
    return z, A, H

def R_of(x, Y):
    return int(3 * x ** 1.5 / math.sqrt(Y)) + 2

def local_is_vertex(Y, x, z, A):
    R = R_of(x, Y)
    lo, hi = max(z + 1, x - R), min(A, x + R)
    xs = list(range(lo, hi + 1)); ys = [Y // t + 1 for t in xs]
    H = lower_hull(xs, ys)
    return any(p[0] == x for p in H if p[0] != lo and p[0] != hi) or (x in (lo, hi) and any(p[0] == x for p in H))

out = {}
for Y in [10 ** 8, 10 ** 9]:
    z, A, H = global_vertices(Y)
    vx = [p[0] for p in H]
    edges = [(vx[i], vx[i + 1] - vx[i]) for i in range(len(vx) - 1)]
    rows = []
    x0 = z
    while x0 < A:
        x1 = min(2 * x0, A)
        L = [(x, l) for x, l in edges if x0 <= x < x1]
        if L:
            mx = max(L, key=lambda t: t[1])
            rows.append(dict(x0=x0, x1=x1, n=len(L), maxlen=mx[1], at=mx[0],
                             ratio=mx[1] / (mx[0] ** 1.5 / math.sqrt(Y)),
                             mean_ratio=float(np.mean([l / (x ** 1.5 / math.sqrt(Y)) for x, l in L]))))
        x0 = x1
    out[str(Y)] = dict(V=len(H), rows=rows)
    for r in rows: print(Y, r)

# P4: mismatches
res = {}
for Y, mode in [(10 ** 7, 'all'), (10 ** 8, 'sample')]:
    z, A, H = global_vertices(Y)
    gv = set(p[0] for p in H)
    xs = range(z + 1, A + 1) if mode == 'all' else random.Random(129).sample(range(z + 2, A), 2000)
    mism = 0; n = 0
    for x in xs:
        if x in (z + 1, A): continue
        n += 1
        if local_is_vertex(Y, x, z, A) != (x in gv): mism += 1
    res[str(Y)] = dict(tested=n, mismatches=mism)
    print('P4', Y, mode, n, 'mismatches', mism)
out['P4'] = res
json.dump(out, open('lemma.json', 'w'), indent=1)
