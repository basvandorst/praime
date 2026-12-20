"""V05 1/p als wandeling: cijfer d_i is een stap in richting hoek 2π·d/10 (lengte 1), kleur = positie in de periode.
De wandeling is periodiek (herhaalt na k = ord_p(10) stappen). De netto-verplaatsing per periode Σ e^{2πi d/10}
is meestal niet 0 (de lus 'driftt'); ze is exact 0 — een echte gesloten lus — voor speciale priemen (61, 131, 181,
461, 491, …, 10 | k). 'in' = de gesloten lus van 1/61 (60 stappen); 'uit' = vijf p naast elkaar. Eigen (nieuw)."""
import sys, time, math, cmath
sys.path.insert(0, 'code'); import r32_common as C
t0 = time.time()

def order(p):
    n = p - 1; divs = []; j = 1
    while j * j <= n:
        if n % j == 0: divs += [j, n // j]
        j += 1
    for d in sorted(set(divs)):
        if pow(10, d, p) == 1: return d
    return n
def cijfers(p):
    r = 1; ds = []
    for _ in range(order(p)):
        r *= 10; ds.append(r // p); r %= p
    return ds
def pad(p, perioden=1):
    ds = cijfers(p) * perioden; x = y = 0.0; xs = [0.0]; ys = [0.0]
    for d in ds:
        a = 2 * math.pi * d / 10; x += math.cos(a); y += math.sin(a); xs.append(x); ys.append(y)
    return xs, ys

# ---- controlemeting: netto-drift per periode; welke p sluiten exact ----
gesloten = []; tot = 0
for p in C.priemen(2000):
    if p in (2, 5): continue
    tot += 1
    z = sum(cmath.exp(2j * math.pi * d / 10) for d in cijfers(p))
    if abs(z) < 1e-6: gesloten.append(p)
print(f'priemen (≠2,5) tot 2000: {tot}; exact gesloten lus (netto-drift = 0): {len(gesloten)} = {len(gesloten)/tot:.3f}')
print('  gesloten < 500:', [g for g in gesloten if g < 500], ' (allemaal 10 | periode)')
for p in [7, 17, 19, 61, 97]:
    z = sum(cmath.exp(2j * math.pi * d / 10) for d in cijfers(p))
    print(f'  p={p:2d}: periode {order(p):2d}, netto-drift |z| = {abs(z):.3f}')

# ---- beeld ----
def teken_pad(img, X0, Y0, X1, Y1, p, perioden=1, dik=2, label=True):
    xs, ys = pad(p, perioden)
    x0, x1 = min(xs), max(xs); y0, y1 = min(ys), max(ys)
    pad_m = 26; w = (X1 - X0 - 2 * pad_m) / max(x1 - x0, 1e-9); h = (Y1 - Y0 - 2 * pad_m) / max(y1 - y0, 1e-9)
    s = min(w, h); cx = (X0 + X1) / 2; cy = (Y0 + Y1) / 2; mx = (x0 + x1) / 2; my = (y0 + y1) / 2
    def P(x, y): return (cx + (x - mx) * s, cy - (y - my) * s)
    n = len(xs) - 1
    for i in range(n):
        Xa, Ya = P(xs[i], ys[i]); Xb, Yb = P(xs[i + 1], ys[i + 1])
        col = C.wiel(i / n); m = int(max(abs(Xb - Xa), abs(Yb - Ya))) + 1
        for t in range(m + 1):
            X = Xa + (Xb - Xa) * t / m; Y = Ya + (Yb - Ya) * t / m
            for ddx in range(-(dik // 2), dik // 2 + 1):
                for ddy in range(-(dik // 2), dik // 2 + 1): img.put(int(X) + ddx, int(Y) + ddy, col)
    img.disc(*P(0, 0), 4, C.ZWART)                        # startpunt
    if label: img.text(X0 + 8, Y0 + 8, '1' + str(p), C.ZWART, 3)

# uit: vijf p (2 perioden om de drift te tonen; 61 sluit)
img = C.Img(900, 900)
cellen = [(0, 0, 450, 450, 7), (450, 0, 900, 450, 17), (0, 450, 450, 900, 19), (450, 450, 900, 900, 97)]
for (X0, Y0, X1, Y1, p) in cellen:
    teken_pad(img, X0, Y0, X1, Y1, p, perioden=2, dik=2)
# rood kader om cel rechtsonder? nee: markeer 61 niet hier; kader toont 'in'-venster = de 61-lus apart.
# toon in plaats een klein 61-cel en kader eromheen in de rechterbovenhoek
teken_pad(img, 600, 20, 880, 300, 61, perioden=1, dik=1, label=True)
for (ax, ay, bx, by) in [(600, 20, 880, 20), (880, 20, 880, 300), (880, 300, 600, 300), (600, 300, 600, 20)]:
    n = int(max(abs(bx - ax), abs(by - ay)))
    for t in range(n + 1):
        X = int(ax + (bx - ax) * t / n); Y = int(ay + (by - ay) * t / n)
        for dd in (-1, 0, 1): img.put(X + dd, Y, (210, 40, 40)); img.put(X, Y + dd, (210, 40, 40))
img.save(C.OUT + '32V05_wandeling_uit.png')

# in: de gesloten lus van 1/61
img = C.Img(900, 900)
teken_pad(img, 0, 0, 900, 900, 61, perioden=1, dik=3)
img.text(20, 860, '161 gesloten lus 60 stappen', C.ZWART, 3)
img.save(C.OUT + '32V05_wandeling_in.png')
print('tijd', round(time.time() - t0, 1), 's')
