"""32V07 spiegelgroep in basis 2 en 10: ⟨b⟩ ∩ (1−⟨b⟩) mod p. De add-with-carry/lagged-Fibonacci-
generator in basis b (Marsaglia–Zaman 1991) bestaat ⟺ de ondergroep ⟨b⟩ ⊂ (Z/p)* haar spiegelbeeld
x→1−x snijdt. Lege overlap = geen generator. In basis 2 is dit de klassieke LFG; in basis 10 de
decimale lag-regel van 1/p (praime 1230/1238). We meten de faallijst en de overlap-fractie |O|/|⟨b⟩|
voor beide bases als functie van p, en het verschil tussen b=2 en b=10."""
import sys, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()

def groep(p, b):
    s = set(); x = 1 % p
    while x not in s:
        s.add(x); x = x * b % p
    return s
def overlap(p, b):
    G = groep(p, b); M = {(1 - u) % p for u in G}
    return G, (G & M)

PR = [p for p in C.PR if p not in (2, 5)]          # oneven priemen ≠ 5
PR2 = [p for p in C.PR if p != 2]                   # b=2: alleen p≠2 nodig (p=5 mag)

# ---- controlemeting ----
faal10 = [p for p in PR if p < 1000 and not overlap(p, 10)[1]]
faal2  = [p for p in PR2 if p < 1000 and not overlap(p, 2)[1]]
print('b=10, faal < 1000:', faal10)
print('b= 2, faal < 1000:', faal2)
print('b= 2 aantal faal < 1000:', len(faal2), ' b=10 aantal faal < 1000:', len(faal10))
def aandeel(b, lim, prs):
    ok = sum(1 for p in prs if p < lim and overlap(p, b)[1]); tot = sum(1 for p in prs if p < lim)
    return ok / tot
print(f'aandeel MET generator < 5000: b=2 {aandeel(2,5000,PR2):.4f}  b=10 {aandeel(10,5000,PR):.4f}')

# ---------- beeld: scatter overlap-fractie vs p ----------
WIT = (255, 255, 255); ZW = (25, 25, 25); RAS = (228, 228, 224)
B10 = (38, 110, 200); B2 = (232, 120, 30); ROOD = (210, 40, 40)
def frame(img, x0, y0, x1, y1, c, d=3):
    for t in range(d):
        img.rect(x0 - t, y0 - t, x1 + t, y0 + 1, c); img.rect(x0 - t, y1 - 1, x1 + t, y1 + t, c)
        img.rect(x0 - t, y0 - t, x0 + 1, y1 + t, c); img.rect(x1 - 1, y0 - t, x1 + t, y1 + t, c)

def scatter(img, X0, Y0, X1, Y1, pmax, rr):
    img.rect(X0, Y0, X1, Y1, WIT)
    # assen: y = fractie 0..1, x = p
    for f in (0.0, 0.25, 0.5, 0.75, 1.0):
        Y = int(Y1 - f * (Y1 - Y0)); img.rect(X0, Y, X1, Y + 1, RAS)
        img.text(X0 + 3, Y - 14, str(int(f * 100)), ZW, 2)
    def put(p, b, col):
        G, O = overlap(p, b); f = len(O) / len(G)
        X = int(X0 + (p / pmax) * (X1 - X0)); Y = int(Y1 - f * (Y1 - Y0))
        img.disc(X, Y, rr if f > 0 else rr + 0.5, col if f > 0 else ROOD)
    for p in PR2:
        if p < pmax: put(p, 2, B2)
    for p in PR:
        if p < pmax: put(p, 10, B10)
    frame(img, X0, Y0, X1, Y1, RAS, 1)

# uit: p tot 2000, beide bases
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
scatter(img, 70, 60, 880, 640, 2000, 2.0)
# legenda (alleen cijfers): rode stip = fractie 0 (geen generator)
img.disc(110, 700, 6, B2);  img.text(128, 693, 2, ZW, 3)
img.disc(110, 740, 6, B10); img.text(128, 733, 10, ZW, 3)
img.disc(110, 780, 6, ROOD); img.text(128, 773, 0, ROOD, 3)
# faaltelling onderaan
img.text(300, 693, len(faal2), B2, 3); img.text(300, 733, len(faal10), B10, 3)
img.text(430, 693, 1000, ZW, 3); img.text(430, 733, 1000, ZW, 3)
# rood kader om het zoomgebied p<200
frame(img, 70, 60, int(70 + (200 / 2000) * 810), 640, ROOD, 3)
img.save(C.OUT + '32V07_spiegelbasis_uit.png')

# in: zoom p < 200 — hier zijn de kleine faalpriemen zichtbaar als rode stippen op y=0
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
X0, Y0, X1, Y1 = 70, 60, 880, 700
img.rect(X0, Y0, X1, Y1, WIT)
for f in (0.0, 0.25, 0.5, 0.75, 1.0):
    Y = int(Y1 - f * (Y1 - Y0)); img.rect(X0, Y, X1, Y + 1, RAS); img.text(X0 + 3, Y - 16, str(int(f * 100)), ZW, 2)
pmax = 200
for p in PR2:
    if p < pmax:
        G, O = overlap(p, 2); f = len(O) / len(G)
        X = int(X0 + (p / pmax) * (X1 - X0)); Y = int(Y1 - f * (Y1 - Y0))
        img.disc(X, Y, 5 if f > 0 else 6, B2 if f > 0 else ROOD)
        if f == 0: img.text(X - 8, Y1 + 6, p, ROOD, 2)
for p in PR:
    if p < pmax:
        G, O = overlap(p, 10); f = len(O) / len(G)
        X = int(X0 + (p / pmax) * (X1 - X0)); Y = int(Y1 - f * (Y1 - Y0))
        img.disc(X, Y, 5 if f > 0 else 6, B10 if f > 0 else ROOD)
        if f == 0: img.text(X - 8, Y1 + 26, p, ROOD, 2)
frame(img, X0, Y0, X1, Y1, RAS, 1)
img.text(X0, 760, 2, B2, 3); img.text(X0, 800, 10, B10, 3)
img.save(C.OUT + '32V07_spiegelbasis_in.png')
print('tijd', round(time.time() - t0, 1), 's')
