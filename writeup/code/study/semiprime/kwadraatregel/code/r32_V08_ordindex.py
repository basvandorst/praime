"""32V08 ord-index: index(p) = (p−1)/ord_p(10). Omdat ord_p(10) | p−1 (Fermat/Lagrange) is dit een
geheel getal = de index van ⟨10⟩ in (Z/p)*. index 1 = 10 is primitieve wortel = volledig-reptende
(cyclische) priem; grote index = 10 is een hoge macht in F_p*. Raster: 16 gereduceerde restklassen
mod 40 (rijen) × p-band (kolommen), kleur = index. Controle: p ≡ 17 mod 40 ⇒ even periode (ord even),
uit writeup/1230 van praime. Verdeling van de index onderaan."""
import sys, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()

def ordp(p, b=10):
    x = b % p; o = 1
    while x != 1:
        x = x * b % p; o += 1
    return o
PR = [p for p in C.PR if p not in (2, 5) and p <= 10000]
idx = {p: (p - 1) // ordp(p) for p in PR}

# ---- controlemeting ----
res17 = [p for p in PR if p % 40 == 17]
even17 = all(ordp(p) % 2 == 0 for p in res17)
print(f'p ≡ 17 mod 40 (n={len(res17)}): ord_p(10) altijd even?  {even17}')
# verdeling van de index
from collections import Counter
cnt = Counter(idx.values()); tot = len(PR)
print('index-verdeling (top): ', [(d, cnt[d], round(cnt[d] / tot, 4)) for d in sorted(cnt)[:8]])
print(f'index 1 (cyclische priemen) fractie: {cnt[1]/tot:.4f}  (Artin basis-10 ≈ 0.3739558)')
print(f'max index: {max(idx.values())}  bij p = {max(PR, key=lambda p: idx[p])}')

# ---------- kleur per index ----------
WIT = (255, 255, 255); ZW = (25, 25, 25); RAS = (232, 232, 228)
PAL = {1: (26, 170, 62), 2: (38, 110, 200), 3: (232, 140, 28), 4: (150, 70, 190),
       5: (0, 160, 175), 6: (210, 190, 20), 8: (120, 90, 40), 10: (235, 110, 150)}
def icol(d):
    if d in PAL: return PAL[d]
    import math
    t = min(1.0, math.log(d) / math.log(80))          # grote index → donkerrood
    return (int(190 + 40 * t), int(60 * (1 - t)), int(60 * (1 - t)))

RESID = [r for r in range(1, 40) if __import__('math').gcd(r, 40) == 1]  # 16 restklassen
rrow = {r: i for i, r in enumerate(RESID)}
def frame(img, x0, y0, x1, y1, c, d=3):
    for t in range(d):
        img.rect(x0 - t, y0 - t, x1 + t, y0 + 1, c); img.rect(x0 - t, y1 - 1, x1 + t, y1 + t, c)
        img.rect(x0 - t, y0 - t, x0 + 1, y1 + t, c); img.rect(x1 - 1, y0 - t, x1 + t, y1 + t, c)

def raster(img, X0, Y0, X1, Y1, pmax, bw):
    img.rect(X0, Y0, X1, Y1, WIT)
    nb = pmax // bw
    cw = (X1 - X0) / nb; ch = (Y1 - Y0) / len(RESID)
    for p in PR:
        if p >= pmax: continue
        col = X0 + (p // bw) * cw; row = Y0 + rrow[p % 40] * ch
        img.rect(int(col), int(row), int(col + cw) + 1, int(row + ch), icol(idx[p]))
    # rijlabels (restklasse mod 40) en rij 17 markeren
    for r in RESID:
        Y = int(Y0 + rrow[r] * ch); img.text(X0 - 30, Y + 1, r, ZW, 2)
    img.rect(X0, Y0, X1, Y0, RAS)
    return ch

# uit: p tot 10000
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
X0, Y0, X1, Y1 = 42, 30, 885, 560
ch = raster(img, X0, Y0, X1, Y1, 10000, 50)
# rij 17 met rood kader (alle even periode) — de zoom in 'in'
r17 = Y0 + rrow[17] * ch
frame(img, X0, int(r17), X1, int(r17 + ch), (210, 40, 40), 2)
# legenda index-kleuren
for i, d in enumerate([1, 2, 3, 4, 5, 6, 8, 20]):
    img.rect(60 + i * 100, 610, 90 + i * 100, 640, icol(d)); img.text(95 + i * 100, 616, d, ZW, 3)
# index-histogram onderaan
hx0, hy1, hy0 = 60, 870, 680; hw = 800
mx = max(cnt.values())
for d in range(1, 41):
    c = cnt.get(d, 0)
    if not c: continue
    X = hx0 + int((d - 1) / 40 * hw); h = int((hy1 - hy0) * c / mx)
    img.rect(X, hy1 - h, X + 16, hy1, icol(d))
img.text(hx0, hy0 - 20, 1, ZW, 2)
img.save(C.OUT + '32V08_ordindex_uit.png')

# in: alleen de 16 rijen voor p < 2000, grof — toont index-structuur per restklasse + rij 17
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
X0, Y0, X1, Y1 = 60, 40, 880, 820
nb = 2000 // 40
cw = (X1 - X0) / nb; ch = (Y1 - Y0) / len(RESID)
for p in PR:
    if p >= 2000: continue
    col = X0 + (p // 40) * cw; row = Y0 + rrow[p % 40] * ch
    img.rect(int(col), int(row) + 1, int(col + cw) + 1, int(row + ch) - 1, icol(idx[p]))
    img.text(int(col) + 2, int(row + ch / 2) - 7, idx[p], WIT if idx[p] > 2 else ZW, 2)
for r in RESID:
    Y = int(Y0 + rrow[r] * ch); img.text(X0 - 48, Y + int(ch / 2) - 7, r, (210, 40, 40) if r == 17 else ZW, 3)
r17 = Y0 + rrow[17] * ch
frame(img, X0 - 2, int(r17), X1 + 2, int(r17 + ch), (210, 40, 40), 2)
img.save(C.OUT + '32V08_ordindex_in.png')
print('tijd', round(time.time() - t0, 1), 's')
