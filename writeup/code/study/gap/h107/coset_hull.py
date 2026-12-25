#!/usr/bin/env python3
"""Gap (i) of gapH105: do congruence-restricted pieces help? (referee gapH107)

For Y and modulus q, split R_Y (band (z, A]) by the residue of y mod q. Each class r is the set of
(x, y' ) with y = q y' + r <= Y/x, a lattice-point region under a convex curve; count the hull edges
(lower hull of the first excluded points, as in the fork's exact representation) of each class and sum.
Prediction from hull scaling (covolume q lattice): total ~ q^(2/3) * V_full. Also the same for residue classes of x.
Also: the window shell {Y < xy <= Y+h} point count against h ln(A/z) (gap ii).
usage: coset_hull.py Y
"""
import sys, math
Y = int(float(sys.argv[1])); A = math.isqrt(Y); z = int(round(Y ** (1 / 3)))

def lower_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0: h.pop()
            else: break
        h.append(p)
    return len(h) - 1

full = lower_hull([(x, Y // x + 1) for x in range(z + 1, A + 1)])
print(f"Y={Y:.3g} z={z} A={A}  full hull edges V+ = {full}")
for q in (2, 3, 5, 10, 30, 100):
    # classes in y: for residue r, column x holds y' <= (Y//x - r)/q, i.e. y' <= floor((Y//x - r)/q); first excluded y' is that + 1
    tot_y = 0
    for r in range(q):
        pts = []
        for x in range(z + 1, A + 1):
            m = (Y // x - r) // q + 1  # first excluded y' (may be <= 0 if no point: still a boundary point of the empty column)
            pts.append((x, m))
        tot_y += lower_hull(pts)
    # classes in x: x = q x' + r
    tot_x = 0
    for r in range(q):
        pts = [(xp, Y // (q * xp + r) + 1) for xp in range((z + 1 - r + q - 1) // q, (A - r) // q + 1) if q * xp + r > z]
        if len(pts) >= 2: tot_x += lower_hull(pts)
    print(f"q={q:<4d} sum over y-classes = {tot_y:<7d} ratio {tot_y/full:.2f}  (q^(2/3) = {q**(2/3):.2f}) | sum over x-classes = {tot_x:<7d} ratio {tot_x/full:.2f}")
# shell count
for h in (10, 20, 100):
    cnt = 0
    for x in range(z + 1, A + 1):
        cnt += (Y + h) // x - Y // x
    print(f"shell h={h}: points {cnt}, h ln(A/z) = {h*math.log(A/z):.0f}, columns with >1 point: {sum(1 for x in range(z+1, A+1) if (Y+h)//x - Y//x > 1)}")
