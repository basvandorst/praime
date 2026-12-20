"""Gedeelde basis voor rastergalerij II (ronde 31): data, beeldklasse met venster (uit/in), zuivere Python."""
import math, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from r19_common import Img, FONT
LIM = 20000
spf = [0] * (LIM + 1)
for i in range(2, LIM + 1):
    if spf[i] == 0:
        for j in range(i, LIM + 1, i):
            if spf[j] == 0: spf[j] = i
SEMI = []
for m in range(9, LIM + 1, 2):
    p = spf[m]; q = m // p
    if q > p and spf[q] == q: SEMI.append(((p + q) // 2, (q - p) // 2, m, p, q))
N = 3000; S = SEMI[:N]; mN = S[-1][2]                       # eerste 3000 getallen van de lijst, m_N = 15689
PR = [i for i in range(3, mN + 1, 2) if spf[i] == i]       # 1830 oneven priemen tot m_N
PRS = set(PR); SEMD = {r[2]: r for r in S}
KLEUR = {3: (214, 39, 40), 5: (255, 127, 14), 7: (188, 189, 34), 11: (44, 160, 44), 13: (31, 119, 180)}
GRIJS = (120, 90, 170); ZWART = (20, 20, 20); LICHT = (236, 236, 232); WIT = (255, 255, 255); RASTER = (215, 215, 210)
def kleur(p): return KLEUR.get(p, GRIJS)
OUT = 'results/beelden/'
def mobius(n):
    r = 1; m = n
    while m > 1:
        p = spf[m]; m //= p
        if m % p == 0: return 0
        r = -r
    return r
def omega(n):
    k = 0; m = n
    while m > 1:
        p = spf[m]; k += 1
        while m % p == 0: m //= p
    return k
def Omega(n):
    k = 0; m = n
    while m > 1: m //= spf[m]; k += 1
    return k
def legendre(a, p):
    """(a/p) voor oneven priem p."""
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

class View:
    """Wereldvenster [x0,x1]×[y0,y1] op een beeld van W×H pixels; y omhoog."""
    def __init__(s, x0, x1, y0, y1, W=900, H=900, bg=WIT):
        s.x0, s.x1, s.y0, s.y1 = x0, x1, y0, y1; s.W, s.H = W, H; s.img = Img(W, H, bg)
        s.sx = (W - 1) / (x1 - x0) if x1 != x0 else 1; s.sy = (H - 1) / (y1 - y0) if y1 != y0 else 1
    def px(s, x, y): return ((x - s.x0) * s.sx, (s.y1 - y) * s.sy)
    def binnen(s, x, y): return s.x0 <= x <= s.x1 and s.y0 <= y <= s.y1
    def stip(s, x, y, r, c):
        if not s.binnen(x, y): return
        X, Y = s.px(x, y)
        if r <= 0.6: s.img.put(int(X), int(Y), c)
        else: s.img.disc(X, Y, r, c)
    def vak(s, x, y, w, h, c):
        """Rechthoek met linkeronderhoek (x,y) en afmeting (w,h) in wereldcoördinaten."""
        if x + w < s.x0 or x > s.x1 or y + h < s.y0 or y > s.y1: return
        X0, Y1 = s.px(x, y); X1, Y0 = s.px(x + w, y + h)
        s.img.rect(int(X0), int(Y0), max(int(X1), int(X0) + 1), max(int(Y1), int(Y0) + 1), c)
    def lijn(s, xa, ya, xb, yb, c):
        Xa, Ya = s.px(xa, ya); Xb, Yb = s.px(xb, yb); n = int(max(abs(Xb - Xa), abs(Yb - Ya))) + 1
        for i in range(n + 1):
            t = i / n; s.img.put(int(Xa + t * (Xb - Xa)), int(Ya + t * (Yb - Ya)), c)
    def kader(s, x0, x1, y0, y1, c=(200, 40, 40)):
        """Toon het ingezoomde venster als rechthoek in het uitgezoomde beeld."""
        for (a, b, c2, d) in [(x0, y0, x1, y0), (x1, y0, x1, y1), (x1, y1, x0, y1), (x0, y1, x0, y0)]: s.lijn(a, b, c2, d, c)
    def tekst(s, x, y, t, c=ZWART, k=2):
        X, Y = s.px(x, y); s.img.text(int(X), int(Y), t, c, k)
    def save(s, path): s.img.save(path)

def tweeluik(naam, teken, box_uit, box_in, W=900, H=900, r_uit=1.5, r_in=4.0, bg=WIT):
    """Maak <naam>_uit.png en <naam>_in.png. teken(view, r) tekent alles met stipstraal r.
    Het ingezoomde venster wordt in het uitgezoomde beeld als rood kader getoond."""
    v = View(*box_uit, W=W, H=H, bg=bg); teken(v, r_uit); v.kader(*box_in); v.save(OUT + naam + '_uit.png')
    v2 = View(*box_in, W=W, H=H, bg=bg); teken(v2, r_in); v2.save(OUT + naam + '_in.png')
    return v, v2
