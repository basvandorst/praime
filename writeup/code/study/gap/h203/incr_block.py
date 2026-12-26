#!/usr/bin/env python3
"""h203: sequential hulls over consecutive Y at a fixed band; records V, V_top, per-hit changes.
Usage: incr_block.py Y0 nY   (band z=round(Y0^(1/3)), A=isqrt(Y0), X_top=Y0^(4/9))"""
import sys, json, math, time

Y0 = int(float(sys.argv[1])); nY = int(sys.argv[2])
z = int(round(Y0 ** (1 / 3))); A = math.isqrt(Y0); Xtop = int(Y0 ** (4 / 9))
xs = list(range(z + 1, A + 1))

def hull(b):
    H = []
    for i, x in enumerate(xs):
        y = b[i]
        while len(H) >= 2:
            (x1, y1), (x2, y2) = H[-2], H[-1]
            if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) <= 0:
                H.pop()
            else:
                break
        H.append((x, y))
    return H

def band_divs(m, lo, hi):
    out = set()
    for d in range(1, math.isqrt(m) + 1):
        if m % d == 0:
            for e in (d, m // d):
                if lo < e <= hi: out.add(e)
    return sorted(out)

t0 = time.time()
b = [Y0 // x + 1 for x in xs]
H = hull(b); verts = set(x for x, _ in H)
def vtop(vs): return sum(1 for x in vs if x > Xtop)
V = [len(verts)]; Vt = [vtop(verts)]
hits = []   # (m, x, dV, dVtop, n_new, n_lost_other, stayed)
viol = 0; maxN = 0; viol_top = 0
for m in range(Y0 + 1, Y0 + nY + 1):
    ds = band_divs(m, z, A)
    Vprev, Vtprev = V[-1], Vt[-1]
    for x in ds:
        b[x - z - 1] += 1
        H = hull(b); nv = set(x_ for x_, _ in H)
        new = nv - verts; lost = verts - nv
        lost_other = len(lost - {x}); stayed = int(x in nv)
        n_new = len(new - {x})
        maxN = max(maxN, n_new)
        hits.append((m, x, len(nv) - Vprev, vtop(nv) - Vtprev, n_new, lost_other, stayed))
        Vprev = len(nv); Vtprev = vtop(nv); verts = nv
    V.append(Vprev); Vt.append(Vtprev)
    if V[-1] - V[-2] < -len(ds): viol += 1
    if Vt[-1] - Vt[-2] < -len(band_divs(m, Xtop, A)): viol_top += 1
    if (m - Y0) % 500 == 0: print(m - Y0, round(time.time() - t0), "viol", viol, viol_top, "maxN", maxN, flush=True)
json.dump(dict(Y0=Y0, nY=nY, z=z, A=A, Xtop=Xtop, V=V, Vt=Vt, hits=hits, viol=viol, viol_top=viol_top, maxN=maxN),
          open(f"incr_{Y0}.json", "w"))
print("done", round(time.time() - t0), "viol", viol, viol_top, "maxN", maxN)
