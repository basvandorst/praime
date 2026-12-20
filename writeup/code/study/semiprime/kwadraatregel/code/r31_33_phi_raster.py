"""33: Euler-φ-raster: (a,b) ingekleurd op φ(m)/m-band. Identiteit: φ(pq) = (p−1)(q−1) = (a−1)² − b²."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
# sequentiële banden (één tint, licht -> donker) voor φ(m)/m
GRENS = [0.70, 0.80, 0.86, 0.90, 0.94]
BAND = [(198, 219, 239), (158, 202, 225), (107, 174, 214), (49, 130, 189), (8, 81, 156), (8, 48, 107)]
def band(x):
    for i, g in enumerate(GRENS):
        if x < g: return BAND[i]
    return BAND[-1]
def teken(v, r):
    for p in (3, 5, 7, 11, 13):                              # p-lijnen b = a − p (dun, grijs)
        v.lijn(p, 0, v.x1, v.x1 - p, C.RASTER)
    for a, b, m, p, q in C.S:
        f = (p - 1) * (q - 1) / m                            # = ((a−1)² − b²)/(a² − b²)
        v.stip(a, b, r, band(f))
C.tweeluik('3133_phi_raster', teken, (0, 2700, 0, 2700), (0, 120, 0, 120), r_uit=1.0, r_in=3.5)
# meting
ok = all((p - 1) * (q - 1) == (a - 1) ** 2 - b ** 2 for a, b, m, p, q in C.S)
print("φ(m) = (a−1)² − b² voor alle 3000:", ok)
# hoeveel stippen liggen in een andere band dan de 'limietband' van hun p-lijn (1−1/p)?
afw = sum(1 for a, b, m, p, q in C.S if band((p - 1) * (q - 1) / m) != band(1 - 1 / p))
print(f"stippen buiten de limietband van hun p-lijn: {afw} van 3000 ({100*afw/3000:.1f} %)")
# φ(m)/m is monotoon in p en q: band is dus een 'trapfunctie' op het veld; bandgrenzen zijn krommen (1-1/p)(1-1/q)=c
for c in GRENS:
    n = sum(1 for a, b, m, p, q in C.S if (p - 1) * (q - 1) / m < c)
    print(f"  φ/m < {c}: {n}")
