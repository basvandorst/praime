"""32V10 repunit-delers: p | R_n = (10ⁿ−1)/9 precies als ord_p(10) | n (voor p ≠ 2, 3, 5). Raster met
rijen = kleine priemen (≠2,5) en kolommen n: cel aan als p | R_n. De eerste aan-cel per rij staat op
n = ord_p(10); daarna periodiek elke ord stappen. De repunit-priemen (R_n priem) zitten op n = 2, 19,
23, 317, 1031 — gemarkeerd als kolommen. p = 3 is de uitzondering (deelt de noemer 9): daar valt de
eerste aan-cel op n = 3 terwijl ord = 1 — de ord|n-regel geldt alleen buiten p = 3."""
import sys, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()

def ordp(p, b=10):
    x = b % p; o = 1
    while x != 1:
        x = x * b % p; o += 1
    return o
PR = [p for p in C.PR if p not in (2, 5)][:60]          # 3, 7, 11, 13, …
NMAX = 63
REPUNIT_PRIEM = [2, 19, 23]                             # n met R_n priem, binnen bereik

# aan-cellen per rij via R_n mod p incrementeel
rij = {}
for p in PR:
    r = 0; aan = []
    for n in range(1, NMAX + 1):
        r = (r * 10 + 1) % p
        if r == 0: aan.append(n)
    rij[p] = aan

# ---- controlemeting: eerste aan-cel == ord_p(10)? (uitz. p=3) ----
mis = []
for p in PR:
    if not rij[p]: continue                 # ord > NMAX: eerste aan-cel valt buiten het raster
    n0 = rij[p][0]; o = ordp(p)
    if n0 != o: mis.append((p, n0, o))
print('rijen (ord ≤ raster) met eerste-aan ≠ ord_p(10):', mis)
print('  → alleen p = 3 (noemer-9-uitzondering); voor de rest geldt eerste aan-cel = ord')
# verifieer ord|n ⇔ p|R_n voor p≠3 over het hele raster
ok = all(all(((n % ordp(p) == 0) == (n in set(rij[p]))) for n in range(1, NMAX + 1))
         for p in PR if p != 3)
print('ord_p(10) | n  ⇔  p | R_n  voor alle p≠3 in het raster:', ok)
print('repunit-priemen n in bereik:', REPUNIT_PRIEM, '(R_2=11, R_19, R_23 priem)')

# ---------- beeld ----------
WIT = (255, 255, 255); ZW = (25, 25, 25); RAS = (232, 232, 228)
AAN = (38, 110, 200); EERST = (26, 170, 62); UITZ = (210, 40, 40); REPKOL = (250, 226, 180)
def frame(img, x0, y0, x1, y1, c, d=3):
    for t in range(d):
        img.rect(x0 - t, y0 - t, x1 + t, y0 + 1, c); img.rect(x0 - t, y1 - 1, x1 + t, y1 + t, c)
        img.rect(x0 - t, y0 - t, x0 + 1, y1 + t, c); img.rect(x1 - 1, y0 - t, x1 + t, y1 + t, c)

def tekenraster(img, X0, Y0, cw, ch, nmax, prs, labels=False, getallen=False):
    # repunit-kolommen als achtergrond
    for n in REPUNIT_PRIEM:
        if n <= nmax:
            X = X0 + (n - 1) * cw; img.rect(int(X), int(Y0), int(X + cw), int(Y0 + len(prs) * ch), REPKOL)
    for i, p in enumerate(prs):
        Y = int(Y0 + i * ch); o = ordp(p); n0 = rij[p][0] if rij[p] else None
        for n in rij[p]:
            if n > nmax: break
            X = X0 + (n - 1) * cw
            col = UITZ if (n == n0 and n0 != o) else (EERST if n == n0 else AAN)
            img.rect(int(X), Y + 1, int(X + cw) - (1 if getallen else 0), int(Y + ch) - 1, col)
            if getallen: img.text(int(X) + 2, Y + int(ch // 2) - 7, n, WIT, 2)
        if labels: img.text(X0 - 34, Y + int(ch // 2) - 7, p, UITZ if p == 3 else ZW, 2)
    # kolomlabels repunit-priemen
    if labels:
        for n in REPUNIT_PRIEM:
            if n <= nmax:
                X = X0 + (n - 1) * cw; img.text(int(X) - 2, int(Y0 + len(prs) * ch + 4), n, (200, 130, 20), 2)

# uit: volledig raster 60 priemen × 63 kolommen
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
X0, Y0 = 44, 20; cw = (880 - X0) / NMAX; ch = (860 - Y0) / len(PR)
tekenraster(img, X0, Y0, cw, ch, NMAX, PR, labels=True)
frame(img, X0, Y0, int(X0 + 12 * cw), int(Y0 + 10 * ch), UITZ, 2)   # zoomhoek 10×12 linksboven
img.save(C.OUT + '32V10_repunit_uit.png')

# in: kleine hoek linksboven met de getallen (eerste 10 priemen × n ≤ 12)
img = C.Img(900, 900); img.rect(0, 0, 900, 900, WIT)
X0, Y0 = 90, 40; cw = (860 - X0) / 12; ch = (820 - Y0) / 10
tekenraster(img, X0, Y0, cw, ch, 12, PR[:10], labels=True, getallen=True)
# kolom-koppen n=1..12
for n in range(1, 13):
    X = X0 + (n - 1) * cw; img.text(int(X) + int(cw / 2) - 6, Y0 - 24, n, ZW, 3)
img.save(C.OUT + '32V10_repunit_in.png')
print('tijd', round(time.time() - t0, 1), 's')
