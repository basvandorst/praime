"""32-09 levende binnenpunten van een gat: driehoek rij g (even, <=60), kolom m (1..g-1), cel = gewicht
rho_m = S({0,m,g})/S({0,g}) voor levende binnenpunten, of dood als een kleine priem p<=7 de restklasse blokkeert
(oneven m: dood mod 2; verder dood mod 3/5/7). Singuliere reeks S(B) = prod_{p<=1000} (1 - nu_B(p)/p)/(1-1/p)^|B|.
Rijen met 6|g hebben ~g/2 levende punten (nooit geblokkeerd mod 3), de overige ~g/3.
Theorie: Hardy-Littlewood k-tupel-vermoeden; rho_m = conditionele dichtheid van een priem op positie m in het gat
(repo STUDY: gat is pas gat als geen binnenpunt priem is). in: zoom g<=30 met rho (x100) in de levende cellen.
Meting: levende fractie per klasse -> 1/2 (6|g) resp 1/3 (overig); sum rho_m ~ aantal verwachte priemen. Zuivere Python."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r14_common import priemen
t0 = time.time()
PR = [p for p in priemen(1000) if p >= 2]

def nu(res, p): return len({r % p for r in res})
def S(B):
    k = len(B); prod = 1.0
    for p in PR:
        v = nu(B, p)
        if v == p: return 0.0
        prod *= (1 - v / p) / ((1 - 1 / p) ** k)
    return prod

GMAX = 60
rows = {}        # g -> list of (m, status) ; status: ('live', rho) | ('dead', p)
S2 = {}
for g in range(2, GMAX + 1, 2):
    s2 = S((0, g)); S2[g] = s2; cells = []
    for m in range(1, g):
        s3 = S((0, m, g))
        if s3 == 0.0:
            bp = next(p for p in PR if nu((0, m, g), p) == p)
            cells.append((m, ('dead', bp)))
        else:
            cells.append((m, ('live', s3 / s2)))
    rows[g] = cells

# meting: levende fractie per klasse en sum rho
def frac(g): return sum(1 for _, st in rows[g] if st[0] == 'live') / (g - 1)
cl6 = [g for g in rows if g % 6 == 0]; clo = [g for g in rows if g % 6 != 0]
allrho = [r for g in rows for _, st in rows[g] if st[0] == 'live' for r in [st[1]]]
print(f'rho-bereik [{min(allrho):.2f}, {max(allrho):.2f}], gemiddeld {sum(allrho)/len(allrho):.2f}')
print('levende fractie 6|g:', [f'{g}:{frac(g):.2f}' for g in cl6])
print('levende fractie overig:', [f'{g}:{frac(g):.2f}' for g in clo[:8]], '...')
print(f'grote g: frac(60)={frac(60):.3f} (6|g, ->1/2), frac(50)={frac(50):.3f}, frac(58)={frac(58):.3f} (->1/3)')
print('sum rho_m per g (verwacht aantal priemen in gat):', {g: round(sum(st[1] for _, st in rows[g] if st[0]=="live"),1) for g in (6,12,30,60)})

# kleuren
DEAD = {2: (45, 45, 60), 3: (95, 95, 105), 5: (140, 140, 145), 7: (175, 175, 178)}
def heat(rho):
    t = max(0.0, min(1.0, (rho - 1.0) / (3.3 - 1.0)))
    a = (255, 244, 200); b = (176, 22, 32)
    return tuple(int(a[i] + t * (b[i] - a[i])) for i in range(3))

def teken(img, x0, y0, cw, rh, numbers=False, gmax=GMAX):
    for g in range(2, gmax + 1, 2):
        ri = (g - 2) // 2; Y = y0 + ri * rh
        # endpoints
        img.rect(x0, Y, x0 + max(cw - 1, 2), Y + rh - 1, (20, 20, 20))
        img.rect(x0 + g * cw, Y, x0 + g * cw + max(cw - 1, 2), Y + rh - 1, (20, 20, 20))
        if g % 6 == 0:
            img.rect(x0 - 8, Y, x0 - 3, Y + rh - 1, C.KLEUR[3])   # 6|g markering links
        for m, st in rows[g]:
            X = x0 + m * cw
            if st[0] == 'dead':
                img.rect(X, Y, X + max(cw - 1, 2), Y + rh - 1, DEAD.get(st[1], (200, 200, 200)))
            else:
                img.rect(X, Y, X + max(cw - 1, 2), Y + rh - 1, heat(st[1]))
                if numbers:
                    img.text(X + 1, Y + rh // 2 - 2, str(int(round(st[1] * 100))), (20, 20, 20), 1)

# uit: volledige driehoek g=2..60
img = C.Img(900, 900)
cw = 14; rh = 29; x0 = 20; y0 = 8
teken(img, x0, y0, cw, rh)
# rood kader om het ingezoomde deel (g<=30, m<=30)
img.rect(x0 - 10, y0, x0 + 31 * cw, y0 + 1, (200, 40, 40))
img.rect(x0 - 10, y0 + 15 * rh, x0 + 31 * cw, y0 + 15 * rh + 1, (200, 40, 40))
img.rect(x0 - 10, y0, x0 - 9, y0 + 15 * rh, (200, 40, 40))
img.rect(x0 + 31 * cw, y0, x0 + 31 * cw + 1, y0 + 15 * rh, (200, 40, 40))
img.save(C.OUT + '3209_binnenpunten_uit.png')

# in: zoom g=2..30 met rho x100 in de levende cellen
img = C.Img(900, 900)
teken(img, 40, 20, 28, 58, numbers=True, gmax=30)
img.save(C.OUT + '3209_binnenpunten_in.png')
print('tijd', round(time.time() - t0, 1), 's')
