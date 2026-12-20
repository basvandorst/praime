"""Vorm 19: kegelsneden door de puzzelrijen 15, 65, 91 (en de oorsprong). Door 4 vaste punten plus een vijfde punt X gaat
precies één kegelsnede (Pascal 1640, Steiner 1832: bundel van kegelsneden); kleur = teken van de discriminant B²−4AC
(ellips / hyperbool). De scheidslijnen zijn de twee parabolen uit de bundel (Steiner/Poncelet)."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
ANK = [(0, 0), (4, 1), (9, 4), (10, 3)]                       # oorsprong + rijen 15, 65, 91
def rij(x, y): return (x * x, x * y, y * y, x, y, 1)
def det(M):
    n = len(M)
    if n == 1: return M[0][0]
    return sum((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(n) if M[0][j])
R = [rij(*P) for P in ANK]
# coëfficiënt c_k(X) = (−1)^k det(5×5 zonder kolom k) = Σ_j G[k][j]·rij(X)_j   (ontwikkeling naar de rij van X, onderste rij)
G = [[0] * 6 for _ in range(6)]
for k in range(6):
    cols = [c for c in range(6) if c != k]
    for idx, j in enumerate(cols):
        rest = [c for c in cols if c != j]
        G[k][j] = (-1) ** k * (-1) ** (4 + idx) * det([[r[c] for c in rest] for r in R])
def coef(x, y):
    rr = rij(x, y); return [sum(G[k][j] * rr[j] for j in range(6)) for k in range(6)]
def disc(x, y):
    A, B, Cc, D, E, F = coef(x, y); return B * B - 4 * A * Cc
# controle: de kegelsnede door de 4 ankers en X gaat inderdaad door alle vijf
X = (7, 2); cf = coef(*X)
assert all(sum(c * r for c, r in zip(cf, rij(*P))) == 0 for P in ANK + [X])
# meting over de lijst (exact geheeltallig)
soort = {}
for a, b, m, p, q in C.S:
    d = disc(a, b); soort[(d > 0) - (d < 0)] = soort.get((d > 0) - (d < 0), 0) + 1
print("  parabool-punten:", [(a, b, m) for a, b, m, p, q in C.S if disc(a, b) == 0], " ellips-punten (eerste 8):", [(a, b, m) for a, b, m, p, q in C.S if disc(a, b) < 0][:8])
print(f"lijstpunten: hyperbool (disc>0) {soort.get(1,0)}, ellips (disc<0) {soort.get(-1,0)}, parabool (disc=0) {soort.get(0,0)}")
RIJ = {15: (4, 1), 21: (5, 2), 39: (8, 5), 65: (9, 4), 91: (10, 3), 115: (14, 9), 209: (15, 4)}
for m, (a, b) in RIJ.items():
    d = disc(a, b); print(f"  rij {m} ({a},{b}): discriminant {d} → {'anker' if (a,b) in ANK else ('hyperbool' if d > 0 else 'ellips' if d < 0 else 'parabool')}")
# tekening: achtergrond per blok van 3×3 px, teken van de discriminant in het blokmidden
ELL = (205, 225, 245); HYP = (250, 225, 200); ELLP = (30, 90, 170); HYPP = (190, 80, 20)
def teken(v, r):
    nb = 300; dx = (v.x1 - v.x0) / nb; dy = (v.y1 - v.y0) / nb
    for i in range(nb):
        x = v.x0 + (i + 0.5) * dx
        for j in range(nb):
            y = v.y0 + (j + 0.5) * dy; d = disc(x, y)
            v.vak(v.x0 + i * dx, v.y0 + j * dy, dx * 1.01, dy * 1.01, HYP if d > 0 else ELL if d < 0 else C.ZWART)
    v.lijn(0, 0, v.x1, v.x1, C.RASTER)
    for a, b, m, p, q in C.S:
        d = disc(a, b); v.stip(a, b, r, HYPP if d > 0 else ELLP if d < 0 else C.ZWART)
    for (a, b) in ANK: v.stip(a, b, r + 3, C.ZWART); v.stip(a, b, r + 1.2, (255, 230, 60))
    if v.x1 - v.x0 < 100:
        for m, (a, b) in RIJ.items(): v.tekst(a + 0.5, b + 1.3, m, C.ZWART, 2)
C.tweeluik('3119_kegelsneden', teken, (-20, 300, -20, 300), (-2, 40, -2, 40), r_uit=1.3, r_in=5.0)
print(f"tijd {time.time()-t0:.1f}s")
