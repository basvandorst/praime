#!/usr/bin/env python3
"""gapH130: increment structure of V(Y) in Y at fixed band. Usage: incr.py Y0 nY"""
import sys, json, math, time
import numpy as np

Y0 = int(float(sys.argv[1])); nY = int(sys.argv[2])
z = int(round(Y0 ** (1 / 3))); A = math.isqrt(Y0)
xs = np.arange(z + 1, A + 1, dtype=np.int64)

def hull_from_b(b):
    """lower hull vertices (indices into xs) of points (xs[i], b[i]); monotone chain, plain ints."""
    H = []
    xl = xs.tolist(); bl = b.tolist()
    for i in range(len(xl)):
        x, y = xl[i], bl[i]
        while len(H) >= 2:
            (x1, y1), (x2, y2) = H[-2], H[-1]
            if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) <= 0:
                H.pop()
            else:
                break
        H.append((x, y))
    return H

def vertex_set(H):
    return set(x for x, _ in H)

def band_divisors(m):
    out = []
    for d in range(1, math.isqrt(m) + 1):
        if m % d == 0:
            for e in (d, m // d):
                if z < e <= A: out.append(e)
    return sorted(set(out))

t0 = time.time()
b = Y0 // xs + 1
H = hull_from_b(b); V = [len(H)]; verts = vertex_set(H)
hits = []  # (m, x, change, was_vertex, nhits_of_m)
per_int = []  # (m, nhits, dV)
for m in range(Y0 + 1, Y0 + nY + 1):
    ds = band_divisors(m)
    Vprev = V[-1]
    for x in ds:
        i = x - (z + 1)
        wasv = x in verts
        b[i] += 1
        H = hull_from_b(b); vn = len(H); verts = vertex_set(H)
        hits.append((m, x, vn - Vprev, int(wasv), len(ds)))
        Vprev = vn
    V.append(Vprev)
    per_int.append((m, len(ds), V[-1] - V[-2]))
    if (m - Y0) % 500 == 0: print(m - Y0, time.time() - t0, flush=True)
json.dump(dict(Y0=Y0, nY=nY, z=z, A=A, V=V, hits=hits, per_int=per_int), open(f"incr_{Y0}.json", "w"))
print("done", time.time() - t0)
