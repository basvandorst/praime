"""Vorm 12: Eisenstein-priemen (Eisenstein 1844, ring Z[ω], norm a²−ab+b²) met norm ≤ m_N, plus lijstgetallen die norm zijn."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
W3 = math.sqrt(3) / 2
def xy(a, b): return (a - b / 2, b * W3)         # a + bω in het complexe vlak, ω = e^{2πi/3}
L = int(math.sqrt(2 * C.mN)) + 2
rep = {}                                          # norm → alle (a,b) met a²−ab+b² = norm ≤ m_N
for a in range(-L, L + 1):
    for b in range(-L, L + 1):
        n = a * a - a * b + b * b
        if 0 < n <= C.mN: rep.setdefault(n, []).append((a, b))
EP = []                                           # Eisenstein-priemen
EP += rep[3]                                      # 1−ω en geassocieerden (norm 3), 6 stuks
for r in C.PR:
    if r % 3 == 1: EP += rep[r]                   # 12 stuks: 6 eenheden × 2 geconjugeerden
    elif r % 3 == 2 and r * r <= C.mN: EP += rep[r * r]   # r zelf, inert: 6 geassocieerden
EP2 = [(a, b) for (a, b) in EP if (a * a - a * b + b * b) > 3 and math.isqrt(a * a - a * b + b * b) ** 2 == a * a - a * b + b * b]
norm_lijst = [row for row in C.S if (row[3] % 3 == 1 and row[4] % 3 == 1) or (row[3] == 3 and row[4] % 3 == 1)]
LIJST = [(m, a, b) for (_, _, m, p, q) in norm_lijst for (a, b) in rep.get(m, [])]
n1 = sum(1 for r in C.PR if r % 3 == 1); n2 = sum(1 for r in C.PR if r % 3 == 2 and r * r <= C.mN)
print(f"Eisenstein-priemen met norm ≤ {C.mN}: {len(EP)} = 6 + 12·{n1} + 6·{n2}")
n11 = sum(1 for row in norm_lijst if row[3] != 3); n3 = len(norm_lijst) - n11
print(f"lijstgetallen die Eisenstein-norm zijn: {len(norm_lijst)}/{len(C.S)} = {len(norm_lijst)/len(C.S):.4f}  (p≡q≡1 mod 3: {n11}; p=3,q≡1 mod 3: {n3})")
print(f"  voorstellingen: {len(LIJST)} roosterpunten (24 per pq met p≡q≡1, 12 per 3q)")
assert all(len(rep[m]) == (24 if p != 3 else 12) for (_, _, m, p, q) in norm_lijst)
R = math.sqrt(C.mN)
ORANJE = (230, 120, 20); BLAUW = (60, 90, 170); ROOD = (200, 40, 40)
def teken(v, r):
    for k in range(6):                            # zes eenheidsrichtingen
        t = k * math.pi / 3; v.lijn(0, 0, R * math.cos(t), R * math.sin(t), C.LICHT)
    for i in range(1440):
        t = i * math.pi / 720; v.stip(R * math.cos(t), R * math.sin(t), 0.5, C.RASTER)
    for (a, b) in EP: v.stip(*xy(a, b), r, BLAUW)
    for (a, b) in EP2: v.stip(*xy(a, b), r + 0.7, ROOD)
    for (m, a, b) in LIJST: v.stip(*xy(a, b), r + 0.3, ORANJE)
    if v.x1 - v.x0 < 100:
        for (m, a, b) in LIJST:
            x, y = xy(a, b)
            if v.binnen(x, y) and 0 < math.atan2(y, x) < math.pi / 6 and m < 700: v.tekst(x + 0.4, y + 0.5, m, C.ZWART, 2)
C.tweeluik('3112_eisenstein', teken, (-R - 1, R + 1, -R - 1, R + 1), (0, 32, 0, 32), r_uit=1.0, r_in=5.0)
print(f"tijd {time.time()-t0:.1f}s")
