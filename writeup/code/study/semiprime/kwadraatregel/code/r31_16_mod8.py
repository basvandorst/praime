"""Vorm 16: hyperboolschillen a²−b² ≡ m (mod 8). Kwadraten mod 8 ∈ {0,1,4} (Gauss 1801, art. 103 e.v.):
m mod 8 wordt volledig bepaald door (a mod 4, b mod 4). Pell-achtige schillen a²−b² = m zijn dus per restklasse gevuld."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
KL = {1: (31, 119, 180), 3: (214, 39, 40), 5: (44, 160, 44), 7: (255, 127, 14)}
tel = {k: 0 for k in KL}
for a, b, m, p, q in C.S: tel[m % 8] += 1
print("m mod 8 over de lijst:", tel, " (verwacht ≈ 750 elk zonder bias)")
# controle: m mod 8 is een functie van (a mod 4, b mod 4)
f = {}
for a, b, m, p, q in C.S: f.setdefault((a % 4, b % 4), set()).add(m % 8)
print("klassen (a mod 4, b mod 4) → m mod 8:", {k: sorted(v) for k, v in sorted(f.items())})
assert all(len(v) == 1 for v in f.values())
# welke (p mod 8, q mod 8) geven welke m mod 8: m ≡ pq; tel de bias per klasse
pq = {}
for a, b, m, p, q in C.S: pq[(p % 8, q % 8)] = pq.get((p % 8, q % 8), 0) + 1
print("(p mod 8, q mod 8):", sorted(pq.items()))
def teken(v, r):
    fijn = v.x1 - v.x0 <= 80
    if fijn:
        for k in range(int(v.x0), int(v.x1) + 1):
            if k % 4 == 0: v.lijn(k, v.y0, k, v.y1, C.RASTER)
        for k in range(int(v.y0), int(v.y1) + 1):
            if k % 4 == 0: v.lijn(v.x0, k, v.x1, k, C.RASTER)
    v.lijn(0, 0, v.x1, v.x1, C.LICHT)
    for a, b, m, p, q in C.S: v.stip(a, b, r, KL[m % 8])
    if fijn:
        for a, b, m, p, q in C.S:
            if v.binnen(a, b): v.tekst(a + 0.25, b + 0.9, m % 8, KL[m % 8], 2)
C.tweeluik('3116_mod8', teken, (0, 300, 0, 300), (60, 100, 20, 60), r_uit=1.5, r_in=6.0)
print(f"tijd {time.time()-t0:.1f}s")
