"""Second check: scipy ConvexHull on ALL lattice points of the disc vs our f0 (5 random radii, R <= 5000)."""
import random, math
import numpy as np
from scipy.spatial import ConvexHull
from disc_avg import f0_from_S
from math import isqrt

random.seed(40)
mism = 0
for k in range(5):
    R = random.randint(300, 5000); j = random.randint(0, 800)
    S = (4*R + j)**2
    xmax = isqrt(S) // 4
    pts = []
    for x in range(-xmax, xmax+1):
        y = isqrt(S - 16*x*x) // 4
        # only the extreme points per column matter for the hull; include both extremes
        pts.append((x, y)); pts.append((x, -y))
    P = np.array(pts, dtype=float)
    hull = ConvexHull(P)
    # ConvexHull may include collinear points? Qhull excludes collinear by default
    v_scipy = len(hull.vertices)
    v_ours = f0_from_S(S)
    ok = v_scipy == v_ours
    mism += (not ok)
    print(f"R={R} j={j} r={R+j/4}: scipy {v_scipy} ours {v_ours} {'OK' if ok else 'MISMATCH'}")
print("mismatches:", mism)
