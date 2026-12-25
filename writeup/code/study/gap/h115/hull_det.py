#!/usr/bin/env python3
"""gapH115: band hull of the points above xy = Y versus the deterministic bound of Alcantara-Blanco-Criado-Santos.

For each Y: points b+(x) = (x, floor(Y/x)+1), x in [1, A], A = isqrt(Y)  (= lattice points with xy >= Y+1, x <= A).
  V_full  = edges of the lower convex hull over x in [1, A]           (the x <= sqrt(Y) half of Alcantara's hull of {xy >= Y+1})
  V_band  = edges of the lower convex hull over the band x in (z, A], z = round(Y^(1/3))
  V_in    = full-hull vertices with x in (z, A]
  B_band  = boundary lattice points of the band hull = sum over edges of gcd(dx, dy)
  bound   = 8.205 (Y+1)^(1/3) (log2(Y+1) + 2) + 2        (Corollary 1.2 of arXiv 2501.19193, applied to n = Y+1, plus the band lemma)
  law     = 0.692543 Y^(1/3) ln(A/z)                     (almost-every law, for comparison)
  B5/12   = 8 sqrt(2 sqrt(Y) V_full) + 24.8 Y^(1/4) ln Y (Lemma B4' of PROOF.md, deterministic bound on B_band)
usage: hull_det.py Y [Y ...]
"""
import sys, math

def lower_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                h.pop()
            else:
                break
        h.append(p)
    return h

for arg in sys.argv[1:]:
    Y = int(float(arg)); A = math.isqrt(Y); z = int(round(Y ** (1 / 3)))
    pts = [(x, Y // x + 1) for x in range(1, A + 1)]
    full = lower_hull(pts)
    band = lower_hull(pts[z:])          # x = z+1 .. A
    Vf, Vb = len(full) - 1, len(band) - 1
    Vin = sum(1 for (x, y) in full if z < x <= A) - 1
    Bb = sum(math.gcd(x2 - x1, abs(y2 - y1)) for (x1, y1), (x2, y2) in zip(band[:-1], band[1:]))
    bound = 8.205 * (Y + 1) ** (1 / 3) * (math.log2(Y + 1) + 2) + 2
    law = 0.692543 * Y ** (1 / 3) * math.log(A / z)
    b512 = 8 * math.sqrt(2 * math.sqrt(Y) * Vf) + 24.8 * Y ** 0.25 * math.log(Y)
    # band lemma check: band-hull vertex set vs full-hull vertices inside the band
    fullin = set((x, y) for (x, y) in full if z < x <= A)
    bandset = set(band)
    extra_band = len(bandset - fullin); missing = len(fullin - bandset)
    print(f"Y={Y:.0e} A={A} z={z} V_full={Vf} V_in={Vin} V_band={Vb} (band-not-full {extra_band}, full-not-band {missing}) "
          f"B_band={Bb} B/V={Bb/Vb:.3f} bound={bound:.0f} bound/V_band={bound/Vb:.1f} law={law:.0f} V_band/law={Vb/law:.3f} "
          f"B5/12={b512:.0f} B5/12/B={b512/Bb:.1f}")
