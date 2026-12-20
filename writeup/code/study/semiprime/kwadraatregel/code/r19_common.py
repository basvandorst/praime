"""Gedeelde hulpfuncties ronde 19 (zuivere Python)."""
import json, math
from r14_common import priemen, zeef, is_sq
RIJEN_M = [15, 21, 39, 65, 91, 115, 209]
def veld():
    return json.load(open('results/lijst_13861.json'))['rows']   # [a,b,m,p,q,flag]
def semipriemen(LIM=300000):
    """Alle oneven semipriemen p<q (p,q oneven priem) ≤ LIM, gesorteerd op m: lijst (m,p,q)."""
    P = [p for p in priemen(LIM // 3) if p > 2]
    S = []
    for i, p in enumerate(P):
        if p * p > LIM: break
        for q in P[i+1:]:
            if p * q > LIM: break
            S.append((p * q, p, q))
    S.sort(); return S
def band(pts):
    """PCA-strook: (relatieve breedte = dwars/langs, |ρ|)."""
    n = len(pts); mx = sum(p[0] for p in pts) / n; my = sum(p[1] for p in pts) / n
    sxx = sum((p[0]-mx)**2 for p in pts); syy = sum((p[1]-my)**2 for p in pts); sxy = sum((p[0]-mx)*(p[1]-my) for p in pts)
    if sxx == 0 or syy == 0: return float('nan'), float('nan')
    th = 0.5 * math.atan2(2*sxy, sxx-syy); c, s = math.cos(th), math.sin(th)
    u = [(p[0]-mx)*c + (p[1]-my)*s for p in pts]; v = [-(p[0]-mx)*s + (p[1]-my)*c for p in pts]
    L = max(u) - min(u); r = abs(sxy) / math.sqrt(sxx*syy)
    return (max(v)-min(v)) / L, r
def pava(xs, ys, ws=None):
    """Isotone (niet-dalende) regressie van ys op gesorteerde xs met gewichten; geeft dict x -> gefit."""
    if ws is None: ws = [1.0]*len(xs)
    blocks = []  # [som_w, som_wy, lijst x]
    for x, y, w in zip(xs, ys, ws):
        blocks.append([w, w*y, [x]])
        while len(blocks) > 1 and blocks[-2][1]/blocks[-2][0] > blocks[-1][1]/blocks[-1][0]:
            b = blocks.pop(); blocks[-1][0] += b[0]; blocks[-1][1] += b[1]; blocks[-1][2] += b[2]
    out = {}
    for sw, swy, xl in blocks:
        for x in xl: out[x] = swy / sw
    return out
def corr(X, Y):
    n = len(X); mx = sum(X)/n; my = sum(Y)/n
    sxx = sum((x-mx)**2 for x in X); syy = sum((y-my)**2 for y in Y); sxy = sum((x-mx)*(y-my) for x, y in zip(X, Y))
    return sxy / math.sqrt(sxx*syy) if sxx > 0 and syy > 0 else float('nan')

import zlib, struct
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

