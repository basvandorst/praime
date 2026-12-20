"""V03 Midy-stelling (Midy 1836): heeft 1/p periode k en is k even, dan sommeren de twee helften van de k
periodecijfers tot 10^(k/2)-1 (alle negens); d.w.z. cijfer j en cijfer j+k/2 sommeren tot 9. Visualisatie: de
periode als ring van k cijfers met de diametraal tegenoverliggende paren (som 9) verbonden. Uitgebreide stelling
(Leavitt 1967): voor elke deler d|k sommeren de d blokken van lengte k/d tot een veelvoud van 10^(k/d)-1."""
import sys, time
sys.path.insert(0, 'code'); import r32_common as C
import math
t0 = time.time()

def order(p):
    n = p - 1; divs = []; j = 1
    while j * j <= n:
        if n % j == 0: divs += [j, n // j]
        j += 1
    for d in sorted(set(divs)):
        if pow(10, d, p) == 1: return d
    return n
def periode(p):
    r = 1; ds = []
    for _ in range(order(p)):
        r *= 10; ds.append(r // p); r %= p
    return ds

# ---- controlemeting: Midy voor alle p ≤ 200 met even periode ----
PB = [p for p in C.priemen(200) if p not in (2, 5)]
even_p = []; midy_ok = 0
for p in PB:
    ds = periode(p); k = len(ds)
    if k % 2: continue
    even_p.append(p)
    h = k // 2
    som = sum(ds[i] + ds[i + h] for i in range(h))      # elk paar moet 9 zijn
    if all(ds[i] + ds[i + h] == 9 for i in range(h)): midy_ok += 1
print(f'priemen ≤ 200 met even periode: {len(even_p)}; Midy (helften → alle negens): {midy_ok}/{len(even_p)}')
# uitgebreide Midy: elke deler d>1 van k, d blokken sommeren tot veelvoud van 10^(k/d)-1
tot = ok = 0
for p in PB:
    ds = periode(p); k = len(ds)
    waarde = sum(d * 10 ** (k - 1 - i) for i, d in enumerate(ds))   # = 10^k·(1/p) afgekapt = (10^k-1)/p
    for d in range(2, k + 1):
        if k % d: continue
        L = k // d
        blok = [sum(ds[b * L + i] * 10 ** (L - 1 - i) for i in range(L)) for b in range(d)]
        tot += 1
        if sum(blok) % (10 ** L - 1) == 0: ok += 1
print(f'uitgebreide Midy (deler d|k, d blokken → veelvoud van 10^(k/d)-1), p≤200: {ok}/{tot} blokdelingen kloppen')

# ---- beeld ----
GRIJS = (200, 200, 195); LIJN = (170, 175, 185); ZW = C.ZWART
def ring(img, cx, cy, R, p, groot=False):
    ds = periode(p); k = len(ds); h = k // 2
    pts = []
    for j in range(k):
        a = 2 * math.pi * j / k - math.pi / 2
        pts.append((cx + R * math.cos(a), cy + R * math.sin(a)))
    if k % 2 == 0:                                       # diameters tussen paren (som 9)
        for j in range(h):
            x0, y0 = pts[j]; x1, y1 = pts[j + h]
            n = int(max(abs(x1 - x0), abs(y1 - y0)))
            for t in range(n + 1): img.put(int(x0 + (x1 - x0) * t / n), int(y0 + (y1 - y0) * t / n), LIJN)
    for j, (x, y) in enumerate(pts):
        col = C.wiel(ds[j] / 10)
        rr = 7 if groot else 3
        img.disc(x, y, rr, (int(col[0] * .8 + 20), int(col[1] * .8 + 20), int(col[2] * .8 + 20)))
        if groot: img.text(int(x) - 3, int(y) - 5, str(ds[j]), ZW, 2)
    img.text(int(cx) - (10 if groot else 7), int(cy) - (7 if groot else 5), str(p), ZW, 3 if groot else 2)

# uit: 3×3 raster van even-periode priemen
img = C.Img(900, 900)
sel = [7, 11, 13, 17, 19, 23, 29, 47, 59]
for i, p in enumerate(sel):
    cx = 150 + (i % 3) * 300; cy = 150 + (i // 3) * 300
    ring(img, cx, cy, 110, p)
# rood kader om de eerste ring (p=7) die groot in 'in' staat
for (ax, ay, bx, by) in [(20, 20, 290, 20), (290, 20, 290, 290), (290, 290, 20, 290), (20, 290, 20, 20)]:
    n = int(max(abs(bx - ax), abs(by - ay)))
    for t in range(n + 1):
        X = int(ax + (bx - ax) * t / n); Y = int(ay + (by - ay) * t / n)
        for dd in (-1, 0, 1): img.put(X + dd, Y, (210, 40, 40)); img.put(X, Y + dd, (210, 40, 40))
img.save(C.OUT + '32V03_midy_uit.png')

# in: één grote ring (1/17, 16 cijfers) + de som-9 paren
img = C.Img(900, 900)
ring(img, 450, 450, 360, 17, groot=True)
img.text(20, 20, '117  som paren 9', ZW, 3)
img.save(C.OUT + '32V03_midy_in.png')
print('tijd', round(time.time() - t0, 1), 's')
