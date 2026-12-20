"""32-50 Palindroomkaart per grondtal (P13 + eigen). Raster priemen p <= 10^4 (x) x basis b = 2..36 (y); een cel is gevuld
als p een palindroom is in basis b, gekleurd naar het aantal cijfers. Twee structuren springen eruit: (1) de lijn b = p - 1,
want p = "11" in basis p-1 (2 cijfers, altijd palindroom) -> rood; (2) de schuine band b ~ sqrt(p), want een driecijferig
palindroom [1,c,1]_b = b^2 + c b + 1 bestaat net als sqrt(p/2) < b <= sqrt(p-1) en b | p-1 -> oranje. Daarboven de losse
palindromen met 4+ cijfers (blauw) en linksboven de triviale eencijferige (p < b, grijs). Uitgezoomd p <= 10^4; ingezoomd
p <= 600. Theorie: palindroompriemen in meerdere grondtallen (bekend), de band/kolom-karakterisering eigen (praime P13)."""
import sys, time
sys.path.insert(0, "code"); import r32_common as C
T0 = time.time()
LIM = 10 ** 4; BMAX = 36
P = [p for p in C.priemen(LIM)]
def cijfers(n, b):
    d = []
    while n: d.append(n % b); n //= b
    return d
def ispal(d): return d == d[::-1]
cel = []                                             # (p, b, aantal_cijfers)
telb = [0] * (BMAX + 1)
for p in P:
    for b in range(2, BMAX + 1):
        d = cijfers(p, b)
        if ispal(d): cel.append((p, b, len(d))); telb[b] += 1
tot = len(cel)
bin_pal = telb[2]
# controle: lijn b = p-1 ("11"); band driecijferig [1,c,1]
lijn = sum(1 for (p, b, L) in cel if b == p - 1 and L == 2)
drie = sum(1 for (p, b, L) in cel if L == 3)
print(f"priemen <= {LIM}: {len(P)}; gevulde cellen (p,b) palindroom: {tot}")
print(f"binair (b=2) palindroompriemen: {bin_pal} (o.a. 3,5,7,17,31,73,107,127,...)")
print(f"cellen op de lijn b = p-1 ('11', 2 cijfers): {lijn}; verwacht = #priemen p met p-1 <= 36 = "
      f"{sum(1 for p in P if 2 <= p-1 <= BMAX)}")
print(f"driecijferige palindromen [1,c,1]_b (de band b ~ sqrt(p)): {drie} cellen")
print("basis b: aantal palindroompriemen <= 10^4")
for b in (2, 3, 4, 10, 16, 36): print(f"  b={b:2d}: {telb[b]}")

def kleur(L):
    return {1: (170, 170, 170), 2: (214, 39, 40), 3: (255, 150, 20)}.get(L, (40, 110, 200))
def teken(v, r):
    for (p, b, L) in cel:
        if v.x0 <= p <= v.x1 and v.y0 <= b <= v.y1: v.stip(p, b, r, kleur(L))
C.tweeluik("3250_palindroomkaart", teken, (0, LIM, 1.5, BMAX + 0.5), (0, 600, 1.5, BMAX + 0.5), r_uit=0.8, r_in=2.6)
print("klaar", round(time.time() - T0, 1), "s")
