"""32V06 lag-regel-raster: per priem p een raster (N, J), 1 ≤ J,N ≤ ord_p(10),
cel aan als p | 10^N + 10^J − 1. Dat is precies de add-with-carry-lag-regel a(n)=a(n−J)+a(n−N)
voor de omgekeerde decimale periode van 1/p (Marsaglia–Zaman 1991; praime 1230/1238).
10^N ≡ 1 − 10^J mod p, dus de cel is aan ⟺ (1−10^J) ∈ ⟨10⟩. De 12 priemen < 1000 met een
LEEG raster = geen enkele lag-regel = 3, 11, 37, 41, 73, 101, 137, 239, 271, 281, 641, 859.
Het raster is symmetrisch in (N, J): uit toont de driehoek J < N, in onthult het volle vierkant."""
import sys, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()

def ordp(p, b=10):
    x = b % p; o = 1
    while x != 1:
        x = x * b % p; o += 1
    return o
def cellen(p):
    """verzameling (N,J), 1≤N,J≤ord, met p | 10^N+10^J−1; ord = periodelengte."""
    o = ordp(p); m = [pow(10, n, p) for n in range(o + 1)]  # m[n]=10^n
    s = set(m[1:o + 1])                                     # ⟨10⟩
    aan = set()
    for N in range(1, o + 1):
        for J in range(1, o + 1):
            if (m[N] + m[J] - 1) % p == 0: aan.add((N, J))
    return o, aan

# ---- controlemeting: de 12 falende priemen < 1000 ----
faal = [p for p in C.PR if p < 1000 and p not in (2, 5) and not cellen(p)[1]]
verwacht = [3, 11, 37, 41, 73, 101, 137, 239, 271, 281, 641, 859]
print('priemen < 1000 met LEEG lag-raster:', faal)
print('verwacht (praime 1230/1238)        :', verwacht)
print('exact gelijk:', faal == verwacht)
print(f'aantal priemen < 1000 (≠2,5): {sum(1 for p in C.PR if p<1000 and p!=5)}, '
      f'met raster: {sum(1 for p in C.PR if p<1000 and p!=5)-len(faal)}')

# ---------- kleuren ----------
WIT = (255, 255, 255); ZW = (25, 25, 25); RAS = (224, 224, 220)
AAN = (38, 110, 200); DIAG = (235, 170, 40); ROOD = (210, 40, 40); FAALVL = (250, 236, 236)
def frame(img, x0, y0, x1, y1, c, d=2):
    for t in range(d): img.rect(x0 - t, y0 - t, x1 + t, y0 + 1, c); img.rect(x0 - t, y1 - 1, x1 + t, y1 + t, c)
    for t in range(d): img.rect(x0 - t, y0 - t, x0 + 1, y1 + t, c); img.rect(x1 - 1, y0 - t, x1 + t, y1 + t, c)

# selectie: 5×5 priemen; faalpriemen 3,11,37,41,73,101 zitten erin
PR25 = [p for p in C.PR if p not in (2, 5)][:25]   # 3,7,11,...,103
def tegel(img, X0, Y0, W, p, groot=False, driehoek=True):
    o, aan = cellen(p); leeg = not aan
    img.rect(X0, Y0, X0 + W, Y0 + W, FAALVL if leeg else WIT)
    # cel-raster o×o binnen W (met kleine marge voor label)
    pad = 20 if groot else 14
    gx0, gy0 = X0 + 4, Y0 + pad; gw = W - 8
    cs = gw / o
    for (N, J) in aan:
        if driehoek and not groot and J >= N: continue
        cx = gx0 + (N - 1) * cs; cy = gy0 + (o - J) * cs
        col = DIAG if (groot and N == J) else AAN
        img.rect(int(cx), int(cy), int(cx + cs) + 1, int(cy + cs) + 1, col)
    if groot and o <= 40:                    # rasterlijntjes in de zoom
        for k in range(o + 1):
            img.rect(int(gx0 + k * cs), gy0, int(gx0 + k * cs) + 1, gy0 + int(o * cs), RAS)
            img.rect(gx0, int(gy0 + k * cs), gx0 + int(o * cs), int(gy0 + k * cs) + 1, RAS)
    if leeg: frame(img, X0 + 2, Y0 + 2, X0 + W - 2, Y0 + W - 2, ROOD, 3)
    img.text(X0 + 5, Y0 + 3, str(p), ROOD if leeg else ZW, 3 if groot else 2)
    return o, len(aan), leeg

# ---- uit: 5×5 galerij, driehoek J<N ----
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
cell = 176; m = 8
for i, p in enumerate(PR25):
    X0 = m + (i % 5) * cell; Y0 = m + (i // 5) * cell
    tegel(img, X0, Y0, cell - 6, p)
# rood kader om de eerste rij (die in 'in' groot staat): 3,7,11,13,17
frame(img, m - 1, m - 1, m + 5 * cell - 5, m + cell - 6, ROOD, 3)
img.save(C.OUT + '32V06_lagraster_uit.png')

# ---- in: de eerste rij groot (3 triviaal leeg, 7 werkt, 11 faalt, 13 werkt) volle vierkant + diagonaal ----
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
for i, p in enumerate((3, 7, 11, 13)):
    X0 = 12 + (i % 2) * 446; Y0 = 12 + (i // 2) * 446
    o, nc, leeg = tegel(img, X0, Y0, 420, p, groot=True, driehoek=False)
    img.text(X0 + 5, Y0 + 392, p, ROOD if leeg else ZW, 3)
img.save(C.OUT + '32V06_lagraster_in.png')
print('tijd', round(time.time() - t0, 1), 's')
