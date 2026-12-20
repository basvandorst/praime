"""32-47 Machten van 2 in het klassengetal h(-4p). v2 = exponent van 2 in h(-4p), berekend door gereduceerde primitieve
binaire kwadratische vormen van discriminant -4p te tellen. De 2-adische waardering ligt grotendeels vast door p mod 8
(genustheorie): v2 = 0 als p == 3 (mod 4), v2 = 1 als p == 5 (mod 8), v2 >= 2 als p == 1 (mod 8), en v2 >= 3 precies als
p = x^2 + 32 y^2 (Barrucand-Cohn 1969). Elke extra laag halveert het aandeel priemen. Een punt per priem p <= 2*10^4 op
(ln p, v2), kleur = de bepalende congruentielaag; de x^2+32y^2-priemen rood. Vanaf v2 = 4 is er geen regel meer -> chaos
boven een deterministische onderbouw. Theorie: Gauss (genera), Barrucand-Cohn 1969 (praime FINDINGS:206, P39)."""
import sys, math, time
from collections import Counter
sys.path.insert(0, "code"); import r32_common as C
T0 = time.time()
LIM = 20000
def hclass(p):
    """klassengetal h(-4p): aantal gereduceerde primitieve vormen (a,b,c), b even, -a<b<=a<=c."""
    fp = 4 * p; h = 0; amax = int(math.isqrt(fp // 3))
    for a in range(1, amax + 1):
        fa = 4 * a; b = -a + 1
        if b & 1: b += 1
        aeven = (a & 1) == 0
        while b <= a:
            num = b * b + fp
            if num % fa == 0:
                cc = num // fa
                if cc >= a and not (cc == a and b < 0) and not (aeven and (cc & 1) == 0):
                    h += 1
            b += 2
    return h
def v2(n):
    k = 0
    while n % 2 == 0: n //= 2; k += 1
    return k
def is32(p):                                       # p = x^2 + 32 y^2 ?
    y = 1
    while 32 * y * y < p:
        r = p - 32 * y * y; s = math.isqrt(r)
        if s * s == r: return True
        y += 1
    return False
pr = C.priemen(LIM); pr = [p for p in pr if p > 2]
data = []; tel = Counter()
for p in pr:
    w = v2(hclass(p)); tel[w] += 1; data.append((p, w))
tot = len(pr)
print("v2-laag: aandeel  (verwacht ~ 100/2^(k+1) %)")
for k in sorted(tel): print(f"  v2={k}: {100*tel[k]/tot:5.1f} %   (verwacht {100/2**(k+1):.1f})")
# genus-controles
ok3 = all((v2(hclass(p)) == 0) for p in pr if p % 4 == 3)
ok5 = all((v2(hclass(p)) == 1) for p in pr if p % 8 == 5)
ok1 = all((v2(hclass(p)) >= 2) for p in pr if p % 8 == 1)
# v2>=3 precies p=x^2+32y^2 onder de p==1 mod 8
p1 = [p for p in pr if p % 8 == 1]
ok8 = all(((v2(hclass(p)) >= 3) == is32(p)) for p in p1)
print(f"controle: h(-12)={hclass(3)}, h(-20)={hclass(5)}, h(-52)={hclass(13)}, h(-68)={hclass(17)} (verwacht 1,2,2,4)")
print(f"genus-regels kloppen: p==3(4)->v2=0 {ok3}; p==5(8)->v2=1 {ok5}; p==1(8)->v2>=2 {ok1}; v2>=3<=>x^2+32y^2 {ok8}")

def kleur(p, w):
    if p % 4 == 3: return (31, 119, 180)          # v2 = 0
    if p % 8 == 5: return (255, 127, 14)          # v2 = 1
    if is32(p): return (214, 39, 40)              # v2 >= 3 laag (x^2+32y^2)
    return (44, 160, 44)                          # v2 = 2 (p==1 mod 8, niet x^2+32y^2)
def teken(v, r):
    for yy in range(0, 9): v.lijn(v.x0, yy, v.x1, yy, (230, 230, 228))
    for (p, w) in data:
        v.stip(math.log(p), w + 0.30 * (((p * 73) % 89) / 89 - 0.5), r, kleur(p, w))
    if v.x1 < 5:                                   # in-beeld: labels bij kleine p
        for (p, w) in data:
            if math.log(p) < v.x1: v.tekst(math.log(p) + 0.02, w + 0.12, str(p), C.ZWART, 2)
C.tweeluik("3247_klassengetal", teken, (1.0, math.log(LIM) + 0.2, -0.6, 8.6), (1.0, 4.0, -0.6, 4.6),
           r_uit=1.0, r_in=4.0)
print("klaar", round(time.time() - T0, 1), "s")
