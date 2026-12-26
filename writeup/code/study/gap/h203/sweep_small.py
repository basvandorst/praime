#!/usr/bin/env python3
"""h203: exhaustive sweep of single-raise effects for Y in [Y1, Y2): band z(Y)=round(Y^(1/3)) .. A(Y)=isqrt(Y) re-fixed
per Y (hull at Y, then raise each band divisor of Y+1 sequentially). Records max new vertices per raise, max of
-(V(Y+1)-V(Y))/d_band(Y+1) and max (V(Y+1)-V(Y))/d_band(Y+1), and a check that no other vertex is destroyed.
Usage: sweep_small.py Y1 Y2"""
import sys, json, math, time
Y1 = int(float(sys.argv[1])); Y2 = int(float(sys.argv[2]))

def hull(pts):
    H = []
    for (x, y) in pts:
        while len(H) >= 2:
            (x1, y1), (x2, y2) = H[-2], H[-1]
            if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) <= 0: H.pop()
            else: break
        H.append((x, y))
    return H

t0 = time.time()
maxN = 0; maxN_at = None; lost_other = 0; worst_down = 0; worst_up = 0; hist = {}
ndown_eq = 0; nY = 0
for Y in range(Y1, Y2):
    z = int(round(Y ** (1 / 3))); A = math.isqrt(Y)
    if A <= z + 1: continue
    m = Y + 1
    ds = [x for x in range(z + 1, A + 1) if m % x == 0]
    if not ds: continue
    nY += 1
    b = {x: Y // x + 1 for x in range(z + 1, A + 1)}
    H = hull([(x, b[x]) for x in range(z + 1, A + 1)]); verts = set(x for x, _ in H); V0 = len(verts)
    for x in ds:
        b[x] += 1
        nv = set(x_ for x_, _ in hull([(x_, b[x_]) for x_ in range(z + 1, A + 1)]))
        lost = verts - nv
        if len(lost - {x}): lost_other += 1
        n_new = len((nv - verts) - {x}); hist[n_new] = hist.get(n_new, 0) + 1
        if n_new > maxN: maxN, maxN_at = n_new, (Y, x)
        verts = nv
    dV = len(verts) - V0
    worst_down = min(worst_down, dV / len(ds)); worst_up = max(worst_up, dV / len(ds))
    if dV == -len(ds): ndown_eq += 1
out = dict(Y1=Y1, Y2=Y2, nY=nY, maxN=maxN, maxN_at=maxN_at, lost_other=lost_other, worst_down=worst_down,
           worst_up=worst_up, ndown_eq=ndown_eq, hist=hist, secs=round(time.time() - t0))
json.dump(out, open(f"sweep_{Y1}_{Y2}.json", "w")); print(out)
