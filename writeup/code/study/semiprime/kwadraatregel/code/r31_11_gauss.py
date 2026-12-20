"""Vorm 11: Gaussische priemen (Gauss 1832) met norm ≤ m_N, plus de lijstgetallen die som van twee kwadraten zijn."""
import sys, os, math, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
R = int(math.isqrt(C.mN)) + 1                      # 126
# alle voorstellingen n = x²+y² met n ≤ m_N
rep = {}
for x in range(R + 1):
    for y in range(x, R + 1):
        n = x * x + y * y
        if n > C.mN: break
        rep.setdefault(n, []).append((x, y))
def alle(x, y):
    """alle tekens en volgordes van (x,y)."""
    out = set()
    for u, v in ((x, y), (y, x)):
        for s in (1, -1):
            for t in (1, -1): out.add((s * u, t * v))
    return out
GP = []                                           # Gaussische priemen a+bi, norm ≤ m_N
GP += list(alle(1, 1))                            # norm 2
for r in C.PR:
    if r % 4 == 1:
        for (x, y) in rep[r]: GP += list(alle(x, y))
    elif r * r <= C.mN:
        GP += [(r, 0), (-r, 0), (0, r), (0, -r)]
GP3 = [(x, y) for (x, y) in GP if x == 0 or y == 0]
LIJST = []                                        # lijstgetallen m = pq als som van twee kwadraten: alle (x,y)
som2 = [row for row in C.S if row[3] % 4 == 1 and row[4] % 4 == 1]
for (a, b, m, p, q) in som2:
    for (x, y) in rep.get(m, []): LIJST += [(m,) + pt for pt in alle(x, y)]
n_pr1 = sum(1 for r in C.PR if r % 4 == 1); n_pr3 = sum(1 for r in C.PR if r % 4 == 3 and r * r <= C.mN)
print(f"Gaussische priemen met norm ≤ {C.mN}: {len(GP)} = 4 + 8·{n_pr1} + 4·{n_pr3}")
print(f"lijstgetallen som van twee kwadraten: {len(som2)}/{len(C.S)} = {len(som2)/len(C.S):.4f} (p≡q≡1 mod 4; verwacht ≈ 1/4)")
print(f"  voorstellingen: {len(LIJST)} roosterpunten (16 per m: r2(pq)=4·4)")
klassen = {}
for row in C.S: klassen[(row[3] % 4, row[4] % 4)] = klassen.get((row[3] % 4, row[4] % 4), 0) + 1
print("  (p mod 4, q mod 4):", sorted(klassen.items()))
# controle: elk m uit de lijst met p≡q≡1 heeft precies 2 wezenlijk verschillende voorstellingen
assert all(len(rep[m]) == 2 for (_, _, m, _, _) in som2)
ORANJE = (230, 120, 20); BLAUW = (60, 90, 170); ROOD = (200, 40, 40)
def teken(v, r):
    v.lijn(v.x0, 0, v.x1, 0, C.RASTER); v.lijn(0, v.y0, 0, v.y1, C.RASTER)
    for k in (1, -1):                              # lichtkegel-achtige diagonalen x=±y als hulplijn
        v.lijn(-R, -k * R, R, k * R, C.LICHT)
    rad = math.sqrt(C.mN)
    for i in range(0, 1440):                       # cirkel norm = m_N
        t = i * math.pi / 720; v.stip(rad * math.cos(t), rad * math.sin(t), 0.5, C.RASTER)
    for (x, y) in GP: v.stip(x, y, r, BLAUW)
    for (x, y) in GP3: v.stip(x, y, r + 0.7, ROOD)
    for (m, x, y) in LIJST: v.stip(x, y, r + 0.3, ORANJE)
    if v.x1 - v.x0 < 100:
        for (m, x, y) in LIJST:
            if x > 0 and y > 0 and v.binnen(x, y) and x < y and m < 700: v.tekst(x + 0.4, y + 0.5, m, C.ZWART, 2)
C.tweeluik('3111_gauss', teken, (-R - 1, R + 1, -R - 1, R + 1), (0, 32, 0, 32), r_uit=1.0, r_in=5.0)
print(f"tijd {time.time()-t0:.1f}s")
