"""31-07 Chebyshev-race (Chebyshev 1853, Rubinstein–Sarnak 1994) mod 4 en mod 3 voor priemen, en dezelfde race voor de
lijstgetallen pq (Dummit–Granville–Kisilevsky 2016: producten van twee priemen hebben een omgekeerde, grotere bias).
pq ≡ 1 (mod 4) ⇔ p ≡ q (mod 4) ⇔ b = (q−p)/2 even."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
t0 = time.time(); mN = C.mN
P = C.PR; Sm = [r[2] for r in C.S]
def race(ns, mod, a, b):
    """Trap van #(n ≡ a) − #(n ≡ b) langs ns; geeft (xs, ys)."""
    xs = [0]; ys = [0]; d = 0
    for n in ns:
        r = n % mod
        if r == a: d += 1
        elif r == b: d -= 1
        else: continue
        xs.append(n); ys.append(d)
    return xs, ys
R = {'p4': race(P, 4, 3, 1), 'p3': race(P, 3, 2, 1), 's4': race(Sm, 4, 1, 3), 's3': race(Sm, 3, 1, 2)}
def race_type(mod, a, b):
    """#(p ≡ q ≡ a) − #(p ≡ q ≡ b) onder de lijstgetallen (de DGK-race)."""
    xs = [0]; ys = [0]; d = 0
    for r in C.S:
        if r[3] % mod == a and r[4] % mod == a: d += 1
        elif r[3] % mod == b and r[4] % mod == b: d -= 1
        else: continue
        xs.append(r[2]); ys.append(d)
    return xs, ys
R['t4'] = race_type(4, 3, 1); R['t3'] = race_type(3, 2, 1)
a33 = sum(1 for r in C.S if r[3] % 4 == 3 and r[4] % 4 == 3); a11 = sum(1 for r in C.S if r[3] % 4 == 1 and r[4] % 4 == 1)
b22 = sum(1 for r in C.S if r[3] % 3 == 2 and r[4] % 3 == 2); b11 = sum(1 for r in C.S if r[3] % 3 == 1 and r[4] % 3 == 1)
print(f'DGK-race: p≡q≡3 (mod 4): {a33} tegen p≡q≡1: {a11} (aandeel {a33/(a33+a11):.3f}); p≡q≡2 (mod 3): {b22} tegen p≡q≡1: {b11} (aandeel {b22/(b22+b11):.3f})')
n41 = sum(1 for m in Sm if m % 4 == 1); n43 = len(Sm) - n41
n31 = sum(1 for m in Sm if m % 3 == 1); n32 = sum(1 for m in Sm if m % 3 == 2); n30 = len(Sm) - n31 - n32
p3 = sum(1 for p in P if p % 4 == 3); p1 = len(P) - p3
f3 = p3 / len(P)
print(f'priemen ≤ {mN}: 3 mod 4: {p3}, 1 mod 4: {p1} (verschil {p3-p1}); min van de race = {min(R["p4"][1])}; mod 3: 2 mod 3 − 1 mod 3 = {R["p3"][1][-1]}')
print(f'lijst: 1 mod 4: {n41}, 3 mod 4: {n43} (verschil {n41-n43}, aandeel 1 mod 4 = {n41/len(Sm):.3f}; onafhankelijkheidsvoorspelling f²+(1−f)² = {f3**2+(1-f3)**2:.3f}); mod 3: 1: {n31}, 2: {n32}, 0 (p=3): {n30}, verschil {n31-n32}')
print(f'race lijst mod 4 ooit negatief? min = {min(R["s4"][1])}; mod 3 min = {min(R["s3"][1])}')
ZWART = C.ZWART; BLAUW = C.KLEUR[13]; ROOD = C.KLEUR[3]; ORANJE = C.KLEUR[5]; GRIJS = (160, 160, 160); PAARS = (120, 90, 170)
def teken(img, box, uit):
    xa, xb, ya, yb = box
    A = Paneel(img, 0, 0, 900, 900, xa, xb, ya, yb); A.xas(2000 if uit else 100); A.yas(20 if uit else 5)
    A.lijn(xa, 0, xb, 0, GRIJS)
    d = 1 if uit else 2
    A.trap(*R['p4'], ZWART, d); A.trap(*R['p3'], GRIJS, d); A.trap(*R['s4'], BLAUW, d); A.trap(*R['s3'], ORANJE, d)
    A.trap(*R['t4'], PAARS, d); A.trap(*R['t3'], ROOD, d)
    A.rand(); return A
box_uit = (0, mN, -40, 400); box_in = (0, 1500, -10, 50)
img = C.Img(900, 900); A = teken(img, box_uit, True); A.kader(*box_in); img.save(C.OUT + '3107_race_uit.png')
img = C.Img(900, 900); teken(img, box_in, False); img.save(C.OUT + '3107_race_in.png')
print('tijd', round(time.time() - t0, 1), 's')
