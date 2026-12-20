"""32V09 ord_p(10)/(p−1)-verdeling = 1/index. Histogram van de fractie f = ord/(p−1) over alle p ≤ 10⁴,
en de dichtheid van priemen met index exact d (Artin-dichtheid per deler). De index-1-fractie
(10 primitieve wortel, cyclische priemen) hoort naar Artin's constante A = 0.3739558 te lopen
(Gauss vermoedde cyclische priemen 1801; Artin 1927; Hooley 1967 onder GRH; Wagstaff 1982 rekende de
per-index-dichtheden). De fractie met index 2 is anomaal groot: geen 1/d²-wet maar Hooley-correctie."""
import sys, time, math
sys.path.insert(0, 'code'); import r31_common as C
from collections import Counter
t0 = time.time()
A = 0.3739558

def ordp(p, b=10):
    x = b % p; o = 1
    while x != 1:
        x = x * b % p; o += 1
    return o
PR = [p for p in C.PR if p not in (2, 5) and p <= 10000]
index = {p: (p - 1) // ordp(p) for p in PR}
frac = {p: ordp(p) / (p - 1) for p in PR}
cnt = Counter(index.values()); tot = len(PR)
dens = {d: cnt[d] / tot for d in cnt}

# ---- controlemeting ----
print(f'priemen p ≤ 10⁴ (≠2,5): {tot}')
print(f'index-1 dichtheid gemeten: {dens[1]:.4f}   Artin A = {A}   verschil {dens[1]-A:+.4f}')
print('dichtheid per index d (gemeten):', [(d, round(dens.get(d, 0), 4)) for d in range(1, 9)])
print(f'som dichtheden = {sum(dens.values()):.4f}   (hoort 1)')
# naieve 1/d²-model vs gemeten (laat zien dat het NIET klopt, vooral d=2)
print('index-2 gemeten %.4f, naief dens1/4 = %.4f  → index 2 veel groter (Hooley)' % (dens[2], dens[1] / 4))

# ---------- beeld ----------
WIT = (255, 255, 255); ZW = (25, 25, 25); RAS = (230, 230, 226); GRN = (26, 170, 62); BLU = (38, 110, 200); ROOD = (210, 40, 40)
PAL = {1: (26, 170, 62), 2: (38, 110, 200), 3: (232, 140, 28), 4: (150, 70, 190),
       5: (0, 160, 175), 6: (210, 190, 20), 8: (120, 90, 40)}
def icol(d):
    if d in PAL: return PAL[d]
    t = min(1.0, math.log(d) / math.log(80)); return (int(190 + 40 * t), int(60 * (1 - t)), int(60 * (1 - t)))
def frame(img, x0, y0, x1, y1, c, d=3):
    for t in range(d):
        img.rect(x0 - t, y0 - t, x1 + t, y0 + 1, c); img.rect(x0 - t, y1 - 1, x1 + t, y1 + t, c)
        img.rect(x0 - t, y0 - t, x0 + 1, y1 + t, c); img.rect(x1 - 1, y0 - t, x1 + t, y1 + t, c)

# uit: histogram van f = ord/(p−1) op [0,1], 100 bins. Pieken bij 1, 1/2, 1/3, …
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
X0, Y0, X1, Y1 = 60, 40, 880, 560; nb = 100
bins = [0] * nb
for p in PR:
    b = min(nb - 1, int(frac[p] * nb)); bins[b] += 1
mx = max(bins)
for i in range(nb):
    if not bins[i]: continue
    X = X0 + int(i / nb * (X1 - X0)); h = int((Y1 - Y0) * bins[i] / mx)
    bw = int((X1 - X0) / nb)
    img.rect(X, Y1 - h, X + bw, Y1, BLU)
# markeer de reciprocals 1, 1/2, 1/3, 1/4, 1/5
for d in (1, 2, 3, 4, 5):
    X = X0 + int((1 / d) * (X1 - X0)); img.rect(X, Y0, X + 1, Y1, RAS); img.text(X - 6, Y1 + 6, d, icol(d), 3)
for g in (0, 25, 50, 75, 100):
    Y = int(Y1 - g / 100 * (Y1 - Y0)); img.text(X0 - 48, Y - 7, int(mx * g / 100), ZW, 2)
frame(img, X0, Y0, X1, Y1, RAS, 1)
img.text(X0, Y1 + 30, 0, ZW, 3); img.text(X1 - 20, Y1 + 30, 1, ZW, 3)
# onder: staafdiagram dichtheid per index d=1..16 + Artin-lijn voor d=1; rood kader = zoom in 'in'
hx0, hy0, hy1, hw = 60, 640, 860, 820
dmx = max(dens.values())
for d in range(1, 17):
    X = hx0 + int((d - 1) / 16 * hw); h = int((hy1 - hy0) * dens.get(d, 0) / dmx); bw = int(hw / 16) - 6
    img.rect(X, hy1 - h, X + bw, hy1, icol(d)); img.text(X + 2, hy1 + 6, d, ZW, 2)
# Artin-niveau A als horizontale lijn op de d-schaal
ya = int(hy1 - (hy1 - hy0) * A / dmx)
for x in range(hx0, hx0 + hw, 10): img.rect(x, ya, x + 5, ya + 1, ROOD)
img.text(hx0 + hw - 70, ya - 16, 3739, ROOD, 2)
frame(img, hx0 - 2, hy0 - 2, hx0 + int(hw * 8 / 16), hy1 + 2, ROOD, 2)
img.save(C.OUT + '32V09_artindichtheid_uit.png')

# in: dichtheid per index d=1..8 groot, met gemeten fractie als getal ×10⁴ en Artin bij d=1
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
X0, Y0, X1, Y1 = 80, 60, 860, 740
dmx = dens[1] * 1.08
for i, d in enumerate(range(1, 9)):
    X = X0 + i * int((X1 - X0) / 8); bw = int((X1 - X0) / 8) - 22
    h = int((Y1 - Y0) * dens.get(d, 0) / dmx)
    img.rect(X, Y1 - h, X + bw, Y1, icol(d))
    img.text(X + 4, Y1 - h - 24, int(round(dens.get(d, 0) * 10000)), ZW, 3)   # dichtheid ×10⁴
    img.text(X + bw // 2 - 6, Y1 + 10, d, ZW, 3)
# Artin-lijn A bij d=1-niveau
ya = int(Y1 - (Y1 - Y0) * A / dmx)
for x in range(X0, X1, 12): img.rect(x, ya, x + 6, ya + 1, ROOD)
img.text(X1 - 90, ya - 20, 3740, ROOD, 3)
img.text(X0, 790, 1, GRN, 3); img.text(X0 + 60, 790, 3806, GRN, 3)   # gemeten index-1 ×10⁴
img.save(C.OUT + '32V09_artindichtheid_in.png')
print('tijd', round(time.time() - t0, 1), 's')
