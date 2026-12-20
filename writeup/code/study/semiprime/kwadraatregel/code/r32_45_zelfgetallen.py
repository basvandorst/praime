"""32-45 Zelfgetallen (Colombiaanse getallen) en het 11-ritme. Een zelfgetal n is niet te schrijven als m + cijfersom(m).
Zeef: markeer alle m + S(m); wat overblijft is zelf. De gaten tussen opeenvolgende zelfgetallen zijn bijna altijd 11
(ongeveer 90 %); de uitzonderingen zijn 2 + 13(t-1) = 2, 15, 28, 41, ... met t = aantal afsluitende negens van q bij n = 10q + r.
Beeld: elk zelfgetal als punt op een raster van breedte 11 (x = n mod 11, y = n // 11); gaten van 11 houden x vast ->
bijna verticale strepen, elk ander gat verspringt de kolom (gekleurd). Uitgezoomd n <= 10^5; ingezoomd n <= 2000.
Theorie: Kaprekar 1949 (zelfgetallen), Volpatti (90 %-observatie); de exacte wet 2 + 13(t-1) is eigen (praime writeup/374)."""
import sys, time
from collections import Counter
sys.path.insert(0, "code"); import r32_common as C
T0 = time.time()
LIM = 10 ** 6
def S(x):
    s = 0
    while x: s += x % 10; x //= 10
    return s
gen = bytearray(LIM + 60)
for m in range(0, LIM + 10):
    t = m + S(m)
    if 0 <= t <= LIM + 59: gen[t] = 1
zelf = [n for n in range(1, LIM + 1) if not gen[n]]
gap = [zelf[i + 1] - zelf[i] for i in range(len(zelf) - 1)]
c = Counter(gap); tot = len(gap)
print(f"zelfgetallen <= {LIM}: {len(zelf)}; aandeel gat 11: {100*c[11]/tot:.1f} %  (praime: 89,8 %)")
print("gat-histogram (verwacht 11 en 2 + 13(t-1) = 2,15,28,41,54):", c.most_common(8))
# controle op de exacte wet 2+13(t-1): elk niet-11-gat moet in {2,15,28,41,...} zitten
wet = set(2 + 13 * (t - 1) for t in range(1, 7))
afw = sum(1 for g in gap if g != 11 and g not in wet)
print(f"gaten buiten 11 en 2+13(t-1): {afw}  (verwacht 0)")

KL = {11: (31, 119, 180), 2: (214, 39, 40), 15: (255, 127, 14), 28: (44, 160, 44), 41: (148, 103, 189)}
GR = (150, 150, 150)
def teken(v, r):
    for i in range(len(zelf) - 1):
        n = zelf[i]; g = gap[i]
        v.stip(n % 11, n // 11, r, KL.get(g, GR))
    if v.y1 < 5000:                     # in-beeld: label de eerste niet-11-gaten
        for i in range(len(zelf) - 1):
            n = zelf[i]; g = gap[i]
            if g != 11 and n // 11 < v.y1: v.tekst(n % 11 + 0.15, n // 11, str(n), C.ZWART, 2)
# uit: volledige reeks (9091 rijen); in: n <= 2000 (y <= 182) om de eerste sprongen te zien
C.tweeluik("3245_zelfgetallen", teken, (-0.6, 10.6, 0, LIM // 11 + 1), (-0.6, 10.6, 0, 182), r_uit=0.6, r_in=3.5)
print("klaar", round(time.time() - T0, 1), "s")
