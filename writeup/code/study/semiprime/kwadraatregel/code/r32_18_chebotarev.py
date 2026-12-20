"""32-18 Chebotarev-strip van x³ − 2 mod p: aantal wortels is 0 (aandeel 1/3), 1 (1/2) of 3 (1/6).
Alle p ≡ 2 (mod 3) geven 1 wortel; binnen p ≡ 1 (mod 3) beslist 2^((p−1)/3) ≡ 1 of 2 een derdemacht is
(3 wortels) of niet (0). Tweede strip x⁴ − 2 (0/2/4). Paneel: (x,y) met x² + 27y² priem — precies de p ≡ 1
(mod 3) met 2 derdemacht (de 1/6-klasse). Chebotarev-dichtheid; Cox 'Primes of the form x²+ny²'."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time()

def roots3(p):
    if p == 3: return 1
    if p % 3 == 2: return 1
    return 3 if pow(2, (p - 1) // 3, p) == 1 else 0
def roots4(p):
    d = math.gcd(4, p - 1)
    return d if pow(2, (p - 1) // d, p) == 1 else 0

# ---- controlemeting: de drie aandelen onder 10⁶ ----
pr = [p for p in C.priemen(1_000_000) if p > 3]
from collections import Counter
c3 = Counter(roots3(p) for p in pr); n = len(pr)
print(f'x³−2 mod p, p ≤ 10⁶ (n={n}): 0 wortels {c3[0]/n:.4f}, 1 wortel {c3[1]/n:.4f}, 3 wortels {c3[3]/n:.4f}')
print('  verwacht Chebotarev: 1/3=0,3333, 1/2=0,5000, 1/6=0,1667  (repo: 0,3338 / 0,5002 / 0,1660)')
c4 = Counter(roots4(p) for p in pr)
print(f'x⁴−2 mod p: 0 wortels {c4[0]/n:.4f}, 2 wortels {c4[2]/n:.4f}, 4 wortels {c4[4]/n:.4f}')
# check: x²+27y²-priemen zijn exact de 3-worteligen (+ de ontaarde p=2,3)
rep = set()
X2, Y2 = 700, 160
Zbig = C.zeef(X2 * X2 + 27 * Y2 * Y2)
for x in range(X2 + 1):
    for y in range(Y2 + 1):
        v = x * x + 27 * y * y
        if v > 3 and Zbig[v]: rep.add(v)
# test alleen waar elke representatie in de box past: p ≤ 100000 ⇒ x ≤ 317 ≤ 700, y ≤ 61 ≤ 160
TB = 100_000
ok = all((roots3(p) == 3) == (p in rep) for p in pr if p <= TB)
mis = [p for p in pr if p <= TB and (roots3(p) == 3) != (p in rep)]
print(f'x²+27y² priem  ⇔  x³−2 heeft 3 wortels  (p ≤ {TB}): {ok}  (tegenvoorbeelden: {mis[:5]})')

# ---------- beeld uit: twee strips ----------
K3 = {0: (42, 62, 140), 1: (170, 170, 170), 3: (236, 110, 40)}
K4 = {0: (42, 62, 140), 2: (170, 170, 170), 4: (236, 110, 40)}
COLS = 150
prU = pr[:COLS * 150]; rowsA = (len(prU) + COLS - 1) // COLS
img = C.Img(900, 900)
A = Paneel(img, 30, 10, 876, 440, 0, COLS, 0, rowsA); A.rand()
for i, p in enumerate(prU):
    col = i % COLS; row = rowsA - 1 - i // COLS
    A.vak(col, row, 1, 1, K3[roots3(p)])
A.kader(0, 6, rowsA - 10, rowsA)                     # eerste 60 priemen -> 'in' links
img.text(30, 448, str(prU[0]), C.ZWART, 2); img.text(760, 448, str(prU[-1]), C.ZWART, 2)
B = Paneel(img, 30, 500, 876, 760, 0, COLS, 0, rowsA); B.rand()
for i, p in enumerate(prU):
    col = i % COLS; row = rowsA - 1 - i // COLS
    B.vak(col, row, 1, 1, K4[roots4(p)])
# legende: aandelen ×1000 (x³−2 rij 800, x⁴−2 rij 850), per kleur
for j, (lab, col) in enumerate([(int(c3[0]/n*1000), K3[0]), (int(c3[1]/n*1000), K3[1]), (int(c3[3]/n*1000), K3[3])]):
    img.text(30 + j * 150, 800, str(lab), col, 3)
for j, (lab, col) in enumerate([(int(c4[0]/n*1000), K4[0]), (int(c4[2]/n*1000), K4[2]), (int(c4[4]/n*1000), K4[4])]):
    img.text(30 + j * 150, 850, str(lab), col, 3)
img.save(C.OUT + '3218_chebotarev_uit.png')

# ---------- beeld in: links de eerste 60 priemen gelabeld, rechts x²+27y²-raster ----------
img = C.Img(900, 900)
L = Paneel(img, 20, 20, 430, 876, 0, 6, 0, 10); L.rand()
for i, p in enumerate(pr[:60]):
    col = i % 6; row = 10 - 1 - i // 6
    L.vak(col + 0.03, row + 0.04, 0.94, 0.92, K3[roots3(p)])
    L.tekst(col + 0.08, row + 0.62, str(p), C.WIT if roots3(p) == 0 else C.ZWART, 2)
R = Paneel(img, 455, 20, 880, 876, 0, X2, 0, Y2); R.rand()
for x in range(X2 + 1):
    for y in range(Y2 + 1):
        v = x * x + 27 * y * y
        if v > 3 and Zbig[v]: R.stip(x, y, 1.1, (40, 120, 60))
img.text(460, 4, '0', C.ZWART, 2)
img.save(C.OUT + '3218_chebotarev_in.png')
print('tijd', round(time.time() - t0, 1), 's')
