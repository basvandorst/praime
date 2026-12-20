"""Vorm 17: 3D-draai van (a, b, ln m): orthografische projecties (Monge 1799) onder drie azimuts;
de blik langs de lichtkegel (φ = 45°) laat alle punten met gelijke p op één verticale lijn vallen."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
AM = 300; Z0, Z1 = math.log(C.S[0][2]), math.log(C.mN)          # venster a ≤ 300 (1115 punten), z = ln m geschaald op [0,1]
P3 = [(a / AM, b / AM, (math.log(m) - Z0) / (Z1 - Z0), p) for a, b, m, p, q in C.S if a <= AM]
print(f"punten met a ≤ {AM}: {len(P3)}")
def proj(x, y, z, phi, eps):
    c, s = math.cos(phi), math.sin(phi); u = -x * s + y * c; d = x * c + y * s
    return u, -d * math.sin(eps) + z * math.cos(eps)
# meting: bezette pixels (300×300) als functie van de azimut, bij elevatie 25° en 0°
def bezet(phi, eps, n=300):
    pts = [proj(x, y, z, phi, eps) for x, y, z, p in P3]
    u0 = min(u for u, v in pts); u1 = max(u for u, v in pts); v0 = min(v for u, v in pts); v1 = max(v for u, v in pts)
    su = (n - 1) / (u1 - u0 or 1); sv = (n - 1) / (v1 - v0 or 1)
    return len({(int((u - u0) * su), int((v - v0) * sv)) for u, v in pts})
for eps_g in (25, 0):
    eps = math.radians(eps_g); res = [(bezet(math.radians(f), eps), f) for f in range(0, 180, 5)]
    lo = min(res); hi = max(res)
    print(f"elevatie {eps_g}°: bezette pixels min {lo[0]} bij φ={lo[1]}°, max {hi[0]} bij φ={hi[1]}° ({len(P3)} punten)")
print("aantal verschillende p in de lijst:", len({r[3] for r in C.S}))
HOEKEN = [20, 45, 80]; EPS = math.radians(35); AFST = 2.4
def teken(v, r):
    fijn = v.x1 - v.x0 < 3
    for k, f in enumerate(HOEKEN):
        if fijn and f != 45: continue
        phi = math.radians(f); ox = k * AFST
        # assen a, b, z vanuit de oorsprong
        for (ex, ey, ez, c) in ((1, 0, 0, (160, 160, 160)), (0, 1, 0, (160, 160, 160)), (0, 0, 1, (120, 160, 220))):
            u0, w0 = proj(0, 0, 0, phi, EPS); u1, w1 = proj(ex, ey, ez, phi, EPS); v.lijn(ox + u0, w0, ox + u1, w1, c)
        for x, y, z, p in P3:
            u, w = proj(x, y, z, phi, EPS); v.stip(ox + u, w, r, C.kleur(p))
        if not fijn: v.tekst(ox - 0.05, -0.75, f, C.ZWART, 3)
# venster "in": rond de punten met a ≤ 200 onder φ = 45°
phi = math.radians(45); ox = AFST
pts = [proj(x, y, z, phi, EPS) for x, y, z, p in P3 if x * AM <= 60]
bx = (ox + min(u for u, w in pts) - 0.02, ox + max(u for u, w in pts) + 0.02, min(w for u, w in pts) - 0.02, max(w for u, w in pts) + 0.02)
# maak het venster vierkant
cx, cy = (bx[0] + bx[1]) / 2, (bx[2] + bx[3]) / 2; h = max(bx[1] - bx[0], bx[3] - bx[2]) / 2
bx = (cx - h, cx + h, cy - h, cy + h)
C.tweeluik('3117_draai3d', teken, (-0.9, 2 * AFST + 1.1, -0.9, 1.15), bx, W=900, H=330, r_uit=0.8, r_in=2.5)
v2 = C.View(*bx, W=900, H=900); teken(v2, 3.0); v2.save(C.OUT + '3117_draai3d_in.png')
print(f"venster in: {tuple(round(t, 3) for t in bx)}; tijd {time.time()-t0:.1f}s")
