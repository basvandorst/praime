"""Paneel: wereldvenster op een deelrechthoek van een gedeelde Img (voor beelden met twee panelen). Zuivere Python."""
import r31_common as C
C.FONT.setdefault("-", "000000111000000"); C.FONT.setdefault(".", "000000000000010")
class Paneel:
    def __init__(s, img, X0, Y0, X1, Y1, x0, x1, y0, y1):
        """Pixelrechthoek [X0,X1)×[Y0,Y1) (Y omlaag) toont wereld [x0,x1]×[y0,y1] (y omhoog)."""
        s.img = img; s.X0, s.Y0, s.X1, s.Y1 = X0, Y0, X1, Y1; s.x0, s.x1, s.y0, s.y1 = x0, x1, y0, y1
        s.sx = (X1 - X0 - 1) / (x1 - x0); s.sy = (Y1 - Y0 - 1) / (y1 - y0)
    def px(s, x, y): return (s.X0 + (x - s.x0) * s.sx, s.Y1 - 1 - (y - s.y0) * s.sy)
    def binnen(s, x, y): return s.x0 <= x <= s.x1 and s.y0 <= y <= s.y1
    def put(s, X, Y, c):
        if s.X0 <= X < s.X1 and s.Y0 <= Y < s.Y1: s.img.put(int(X), int(Y), c)
    def stip(s, x, y, r, c):
        if not s.binnen(x, y): return
        X, Y = s.px(x, y)
        if r <= 0.6: s.put(int(X), int(Y), c)
        else:
            r2 = r * r
            for dy in range(-int(r), int(r) + 1):
                dx = int((r2 - dy * dy) ** 0.5)
                s.img.rect(max(int(X) - dx, s.X0), max(int(Y) + dy, s.Y0), min(int(X) + dx + 1, s.X1), min(int(Y) + dy + 1, s.Y1), c)
    def vak(s, x, y, w, h, c):
        if x + w < s.x0 or x > s.x1 or y + h < s.y0 or y > s.y1: return
        Xa, Yb = s.px(max(x, s.x0), max(y, s.y0)); Xb, Ya = s.px(min(x + w, s.x1), min(y + h, s.y1))
        s.img.rect(int(Xa), int(Ya), max(int(Xb), int(Xa) + 1), max(int(Yb), int(Ya) + 1), c)
    def lijn(s, xa, ya, xb, yb, c, dik=1):
        Xa, Ya = s.px(xa, ya); Xb, Yb = s.px(xb, yb); n = int(max(abs(Xb - Xa), abs(Yb - Ya))) + 1
        for i in range(n + 1):
            t = i / n; X = int(Xa + t * (Xb - Xa)); Y = int(Ya + t * (Yb - Ya))
            if dik == 1: s.put(X, Y, c)
            else:
                for d in range(-(dik // 2), dik // 2 + 1): s.put(X, Y + d, c); s.put(X + d, Y, c)
    def kromme(s, xs, ys, c, dik=1):
        for i in range(len(xs) - 1): s.lijn(xs[i], ys[i], xs[i + 1], ys[i + 1], c, dik)
    def trap(s, xs, ys, c, dik=1):
        """Trapfunctie: horizontaal tot volgende x, dan verticaal."""
        for i in range(len(xs) - 1):
            s.lijn(xs[i], ys[i], xs[i + 1], ys[i], c, dik); s.lijn(xs[i + 1], ys[i], xs[i + 1], ys[i + 1], c, dik)
    def kader(s, x0, x1, y0, y1, c=(200, 40, 40)):
        for (a, b, c2, d) in [(x0, y0, x1, y0), (x1, y0, x1, y1), (x1, y1, x0, y1), (x0, y1, x0, y0)]: s.lijn(a, b, c2, d, c, 2)
    def rand(s, c=C.RASTER):
        s.img.rect(s.X0, s.Y0, s.X1, s.Y0 + 1, c); s.img.rect(s.X0, s.Y1 - 1, s.X1, s.Y1, c)
        s.img.rect(s.X0, s.Y0, s.X0 + 1, s.Y1, c); s.img.rect(s.X1 - 1, s.Y0, s.X1, s.Y1, c)
    def tekst(s, x, y, t, c=C.ZWART, k=2):
        X, Y = s.px(x, y); s.img.text(int(X), int(Y), t, c, k)
    def tekstpx(s, dX, dY, t, c=C.ZWART, k=2): s.img.text(s.X0 + dX, s.Y0 + dY, t, c, k)
    def xas(s, stap, c=C.RASTER, label=True, k=2):
        import math
        v = math.ceil(s.x0 / stap) * stap
        while v <= s.x1:
            s.lijn(v, s.y0, v, s.y1, c)
            if label:
                X, Y = s.px(v, s.y0); s.img.text(int(X) + 2, int(Y) - 6 * k, str(int(v)) if float(v).is_integer() else f'{v:g}', C.ZWART, k)
            v += stap
    def yas(s, stap, c=C.RASTER, label=True, k=2):
        import math
        v = math.ceil(s.y0 / stap) * stap
        while v <= s.y1:
            s.lijn(s.x0, v, s.x1, v, c)
            if label: s.tekst(s.x0, v, str(int(v)) if float(v).is_integer() else f'{v:g}', C.ZWART, k)
            v += stap
