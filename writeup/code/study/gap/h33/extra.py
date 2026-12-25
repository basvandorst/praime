import math, sys
sys.path.insert(0, '.')
from hulls import disc, ellipse, cubic, CV
import numpy as np
# convergence and scatter of C_v on the disc
print("disc C_v = V/(2 pi R^(2/3)) at many R:")
for R in [300, 1000, 3000, 10000, 30000, 100000, 100003, 100007, 100019, 141421, 200000, 300000]:
    V, f2 = disc(R); print(f"  R={R:7d} V={V:6d} C_v={V/(2*math.pi*R**(2/3)):.4f} frac2={f2:.3f}")
print("ellipse C_v at R = 30000, 200000:")
for R in [30000, 200000]:
    V, f2 = ellipse(R); print(f"  R={R:7d} V={V:6d} C_v={V/(2*math.pi*2**(1/3)*R**(2/3)):.4f} frac2={f2:.3f}")
print("cubic C_v at R = 3e5, 3e6:")
for R in [300000, 3000000]:
    V, f2 = cubic(R); print(f"  R={R:8d} V={V:6d} C_v={V/(0.75*2**(1/3)*R**(2/3)):.4f} frac2={f2:.3f}")
# independent check of the hull code: scipy ConvexHull on all lattice points of a small disc
try:
    from scipy.spatial import ConvexHull
    for R in [50, 200, 700]:
        pts = np.array([(x, y) for x in range(-R, R+1) for y in range(-R, R+1) if x*x+y*y <= R*R])
        h = ConvexHull(pts)
        V, _ = disc(R)
        print(f"check R={R}: scipy vertices {len(h.vertices)}  ours {V}")
except Exception as e:
    print("scipy check failed:", e)
