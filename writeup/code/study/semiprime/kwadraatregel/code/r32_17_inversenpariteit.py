"""32-17 Pariteiten van inversen mod p: de permutatie x → x⁻¹ (x = 1…p−1) als raster, punt gekleurd naar de
pariteit van (x, x⁻¹): oneven-oneven (blauw), even-even (rood), gemengd (grijs). Stelling (Zhang Wenpeng, via
Kloosterman–Weil): #even-even = #oneven-oneven + 1, dus blauw − rood = −1 voor élke p. Puntsymmetrie om het
midden: (x, x⁻¹) ↦ (p−x, p−x⁻¹) wisselt oneven-oneven ↔ even-even, vandaar de bijna-gelijke tellingen."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time()
BLAUW = (40, 90, 205); ROOD = (212, 40, 40); GRIJS = (165, 165, 165)

def tel(p):
    """telt over x = 2…p−1; de triviale vaste punt (1,1) wordt — zoals in de repo — weggelaten,
    waardoor #oneven-oneven = #even-even − 1 (anders zijn ze exact gelijk: τ(x)=p−x pairt ze)."""
    oo = ee = ge = 0
    for x in range(2, p):
        inv = pow(x, p - 2, p)
        if x & 1 and inv & 1: oo += 1
        elif not (x & 1) and not (inv & 1): ee += 1
        else: ge += 1
    return oo, ee, ge

# ---- controlemeting: blauw − rood = −1 voor elke priem ----
afw = []
for p in C.priemen(1200):
    if p == 2: continue
    oo, ee, ge = tel(p)
    if oo - ee != -1: afw.append((p, oo - ee))
print(f'priemen 3…1200 getest: {len(C.priemen(1200)) - 1}; gevallen met blauw − rood ≠ −1 (x≥2): {afw}')
for p in (211, 1009):
    oo, ee, ge = tel(p); print(f'  p={p}: oneven-oneven {oo}, even-even {ee}, gemengd {ge}; oo−ee={oo-ee}; gemengd≈p/2={ (p-1)/2:.0f}')

def punten(p):
    return [(x, pow(x, p - 2, p)) for x in range(1, p)]

# ---------- beeld uit: p = 1009, met onderstrook oo − ee = −1 ----------
img = C.Img(900, 900)
P = Paneel(img, 40, 10, 876, 740, 0, 1009, 0, 1009); P.rand()
for x, inv in punten(1009):
    c = BLAUW if (x & 1 and inv & 1) else ROOD if (not x & 1 and not inv & 1) else GRIJS
    P.stip(x, inv, 1.3, c)
P.kader(0, 211, 0, 211)                                   # schaal van het 'in'-beeld (p=211)
for v in (0, 505, 1009): img.text(int(P.px(v, 0)[0]) - 8, 744, str(v), C.ZWART, 2)
img.text(6, int(P.px(0, 505)[1]), '505', C.ZWART, 2)
# onderstrook: oo − ee tegen p (vlakke lijn op −1)
Q = Paneel(img, 40, 780, 876, 884, 0, 1009, -3, 1); Q.rand(); Q.yas(1)
for p in C.priemen(1009):
    if p == 2: continue
    oo, ee, ge = tel(p); Q.stip(p, oo - ee, 1.5, (30, 120, 40))
img.text(6, 784, '1', C.ZWART, 2); img.text(2, 876, '-3', C.ZWART, 2)
img.save(C.OUT + '3217_inversenpariteit_uit.png')

# ---------- beeld in: p = 211, grotere punten + tellingen ----------
img = C.Img(900, 900)
P = Paneel(img, 40, 40, 876, 876, 0, 211, 0, 211); P.rand()
for x, inv in punten(211):
    c = BLAUW if (x & 1 and inv & 1) else ROOD if (not x & 1 and not inv & 1) else GRIJS
    P.stip(x, inv, 3.0, c)
oo, ee, ge = tel(211)
P.lijn(0, 0, 211, 211, (210, 210, 210)); P.lijn(0, 211, 211, 0, (210, 210, 210))
img.text(55, 50, str(oo), BLAUW, 3); img.text(55, 85, str(ee), ROOD, 3); img.text(55, 120, str(ge), GRIJS, 3)
for v in (0, 105, 211): img.text(int(P.px(v, 0)[0]) - 8, 880, str(v), C.ZWART, 2)
img.save(C.OUT + '3217_inversenpariteit_in.png')
print('tijd', round(time.time() - t0, 1), 's')
