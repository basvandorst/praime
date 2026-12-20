"""Eigen PNG-rasterizer (geen PIL/browser beschikbaar): beelden van het semipriemveld voor analyse."""
import json, zlib, struct, sys
D = json.load(open('results/lijst_13861.json'))['rows']   # [a,b,m,p,q,flag]
MEXP = {3:2, 7:3, 31:5, 127:7}
COL = {'bg':(255,255,255),'grid':(228,226,220),'grid10':(200,197,190),'grid100':(150,147,140),
       'lijst':(42,120,214),'nieuw':(235,104,52),2:(44,154,91),3:(138,79,211),5:(26,160,168),7:(194,51,143),'goud':(217,163,0),
       'toe':(240,238,232),'txt':(255,255,255),'ink':(30,30,30)}
FONT = {'0':"111101101101111",'1':"010110010010111",'2':"111001111100111",'3':"111001111001111",'4':"101101111001001",
        '5':"111100111001111",'6':"111100111101111",'7':"111001001001001",'8':"111101111101111",'9':"111101111001111"}

class Img:
    def __init__(s, w, h, bg=(255,255,255)):
        s.w, s.h = w, h; s.px = bytearray(bg * (w * h))
    def put(s, x, y, c):
        if 0 <= x < s.w and 0 <= y < s.h: i = 3 * (y * s.w + x); s.px[i:i+3] = bytes(c)
    def rect(s, x0, y0, x1, y1, c):
        x0, y0 = max(x0, 0), max(y0, 0); x1, y1 = min(x1, s.w), min(y1, s.h)
        if x1 <= x0 or y1 <= y0: return
        row = bytes(c) * (x1 - x0)
        for y in range(y0, y1): i = 3 * (y * s.w + x0); s.px[i:i+3*(x1-x0)] = row
    def disc(s, cx, cy, r, c):
        r2 = r * r
        for dy in range(-int(r), int(r) + 1):
            dx = int((r2 - dy * dy) ** 0.5)
            s.rect(int(cx) - dx, int(cy) + dy, int(cx) + dx + 1, int(cy) + dy + 1, c)
    def ring(s, cx, cy, r, w, c):
        for dy in range(-int(r) - 1, int(r) + 2):
            for dx in range(-int(r) - 1, int(r) + 2):
                d = (dx * dx + dy * dy) ** 0.5
                if r - w <= d <= r: s.put(int(cx) + dx, int(cy) + dy, c)
    def text(s, x, y, t, c, k=1):
        for ch in str(t):
            g = FONT.get(ch)
            if g:
                for i, bit in enumerate(g):
                    if bit == '1': s.rect(x + (i % 3) * k, y + (i // 3) * k, x + (i % 3 + 1) * k, y + (i // 3 + 1) * k, c)
            x += 4 * k
    def save(s, path):
        raw = b''.join(b'\x00' + bytes(s.px[3*y*s.w:3*(y+1)*s.w]) for y in range(s.h))
        def chunk(t, d): return struct.pack('>I', len(d)) + t + d + struct.pack('>I', zlib.crc32(t + d) & 0xffffffff)
        open(path, 'wb').write(b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', s.w, s.h, 8, 2, 0, 0, 0))
                               + chunk(b'IDAT', zlib.compress(raw, 6)) + chunk(b'IEND', b''))

def kleur(r):
    if ((r[2] + 1) & r[2]) == 0: return COL['goud']
    for v in (r[4], r[3]):
        if v in MEXP: return COL[MEXP[v]]
    return COL['lijst'] if r[5] == 0 else COL['nieuw']

def veld(pad, xs, ys, X0, X1, Y0, Y1, cel, toegestaan=None, getal=False, grid=True, marge=0):
    W = (X1 - X0 + 1) * cel + marge; H = (Y1 - Y0 + 1) * cel + marge
    im = Img(W, H)
    def sx(x): return marge + (x - X0) * cel
    def sy(y): return (Y1 - y) * cel
    if toegestaan:
        for x in range(X0, X1 + 1):
            for y in range(Y0, Y1 + 1):
                if toegestaan(x, y): im.rect(sx(x), sy(y), sx(x) + cel, sy(y) + cel, COL['toe'])
    if grid and cel >= 3:
        for x in range(X0, X1 + 2):
            c = COL['grid100'] if (x - 1) % 100 == 0 else COL['grid10'] if (x - 1) % 10 == 0 else COL['grid']
            if cel >= 6 or (x - 1) % 10 == 0: im.rect(sx(x), 0, sx(x) + 1, H, c)
        for y in range(Y0, Y1 + 2):
            c = COL['grid100'] if (y - 1) % 100 == 0 else COL['grid10'] if (y - 1) % 10 == 0 else COL['grid']
            if cel >= 6 or (y - 1) % 10 == 0: im.rect(0, sy(y) + cel, W, sy(y) + cel + 1, c)
    for r, x, y in zip(D, xs, ys):
        if X0 <= x <= X1 and Y0 <= y <= Y1:
            cx, cy = sx(x) + cel / 2, sy(y) + cel / 2
            if cel <= 2: im.rect(sx(x), sy(y), sx(x) + cel, sy(y) + cel, kleur(r))
            else: im.disc(cx, cy, cel * 0.42, kleur(r))
            if ((r[2] + 1) & r[2]) == 0 and cel >= 3: im.ring(cx, cy, cel * 0.6 + 1, 2, COL['ink'])
            if getal and cel >= 18:
                k = 1 if len(str(r[2])) * 4 * 1 <= cel * 0.8 else 1
                t = str(r[2]); im.text(int(cx - len(t) * 2 + 0.5), int(cy - 2.5), t, COL['txt'], 1)
    if marge:
        for x in range(X0, X1 + 1):
            if x % 10 == 0: im.text(sx(x) + cel // 2 - 4, H - 7, x, COL['ink'])
        for y in range(Y0, Y1 + 1):
            if y % 10 == 0: im.text(1, sy(y) + cel // 2 - 2, y, COL['ink'])
    im.save(pad); print(pad, W, H)

A = [r[0] for r in D]; B = [r[1] for r in D]; P = [r[3] for r in D]; Q = [r[4] for r in D]
toe = lambda a, b: (a + b) % 2 == 1 and ((a % 3 == 0) != (b % 3 == 0))
veld('results/beelden/01_ab_veld.png', A, B, 1, 994, 1, 497, 2)
veld('results/beelden/02_ab_lijst_zoom.png', A, B, 1, 60, 1, 45, 20, toegestaan=toe, getal=True, marge=14)
veld('results/beelden/03_ab_rand_b_klein.png', A, B, 1, 200, 1, 40, 8, toegestaan=toe, marge=14)
veld('results/beelden/04_pq_veld.png', P, Q, 1, 1000, 1, 1000, 1)
veld('results/beelden/05_pq_zoom.png', P, Q, 1, 100, 1, 100, 9, marge=14)
veld('results/beelden/06_ab_midden.png', A, B, 300, 420, 1, 120, 8, toegestaan=toe, marge=14)
veld('results/beelden/07_ab_zonder_toe.png', A, B, 1, 120, 1, 90, 10, marge=14)
