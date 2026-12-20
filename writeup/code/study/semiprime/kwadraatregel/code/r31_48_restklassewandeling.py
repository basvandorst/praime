"""Ronde 31.48: toevalswandeling van restklassen mod 4: stap +1 als n ≡ 1, −1 als n ≡ 3 (mod 4), voor de priemen
(Chebyshev 1853: ≡ 3 loopt voor; Leech 1957: eerste ommekeer bij 26 861; Rubinstein–Sarnak 1994) en voor de lijst
(m = pq ≡ 1 ⇔ p ≡ q mod 4). Pólya 1919-achtige wandeling L(n) = Σλ(k) als vergelijking (Haselgrove 1958)."""
import sys, math, time
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
def wandel(lst):
    w = [0]
    for n in lst: w.append(w[-1] + (1 if n % 4 == 1 else -1))
    return w
Wp = wandel(C.PR); Ws = wandel([r[2] for r in C.S])
# Pólya/Liouville-wandeling over alle n ≤ m_N als derde lijn (op de index n, niet per priem)
lam = [0] * (C.mN + 1); lam[1] = 1
for n in range(2, C.mN + 1): lam[n] = -lam[n // C.spf[n]]
Lp = [0]
for n in range(1, C.mN + 1): Lp.append(Lp[-1] + lam[n])
def stat(w, naam):
    n = len(w) - 1; neg = sum(1 for x in w[1:] if x < 0) / n; pos = sum(1 for x in w[1:] if x > 0) / n
    print(f'{naam:8s} eind = {w[-1]:5d}  eind/√n = {w[-1] / math.sqrt(n):6.2f}  min = {min(w):5d}  max = {max(w):4d}  aandeel < 0: {neg:.3f}  aandeel > 0: {pos:.3f}')
stat(Wp, 'priemen'); stat(Ws, 'lijst'); stat(Lp, 'Liouville')
# voorspelling voor de lijst uit de marginale priembias: P(m≡1) = f1² + f3² met f1 het aandeel priemen ≡ 1 onder de factoren
fac = [r[3] for r in C.S] + [r[4] for r in C.S]; f1 = sum(1 for p in fac if p % 4 == 1) / len(fac)
print('aandeel factoren ≡ 1 (mod 4):', round(f1, 4), ' → P(m ≡ 1) bij onafhankelijkheid =', round(f1 ** 2 + (1 - f1) ** 2, 4),
      ' waargenomen:', round(sum(1 for r in C.S if r[2] % 4 == 1) / len(C.S), 4))
for p0 in (3, 5, 7):
    sub = [r for r in C.S if r[3] == p0]
    print(f'  p = {p0}: {len(sub)} getallen, aandeel m ≡ 1 = {sum(1 for r in sub if r[2] % 4 == 1) / len(sub):.3f}')
RO = (214, 39, 40); BL = (31, 119, 180); GR = (120, 120, 120)
def teken(v, r):
    for yy in range(int(v.y0), int(v.y1) + 1, 10 if v.y1 - v.y0 > 60 else 2): v.lijn(v.x0, yy, v.x1, yy, C.RASTER)
    v.lijn(v.x0, 0, v.x1, 0, C.ZWART)
    n = 300                                                              # ±√n en ±2√n omhulsels
    for i in range(n):
        x0 = v.x0 + (v.x1 - v.x0) * i / n; x1 = v.x0 + (v.x1 - v.x0) * (i + 1) / n
        for s in (1, -1, 2, -2): v.lijn(x0, s * math.sqrt(x0), x1, s * math.sqrt(x1), (200, 200, 200))
    for w, c in ((Ws, BL), (Wp, RO)):
        pts = [(i, w[i]) for i in range(len(w)) if v.x0 <= i <= v.x1]
        for i in range(len(pts) - 1): v.lijn(pts[i][0], pts[i][1], pts[i + 1][0], pts[i + 1][1], c)
        if r > 2:
            for x, y in pts: v.stip(x, y, r - 1, c)
    v.tekst(v.x0 + (v.x1 - v.x0) * 0.01, v.y1 - (v.y1 - v.y0) * 0.01, int(v.y1), C.ZWART, 2)
    v.tekst(v.x0 + (v.x1 - v.x0) * 0.01, v.y0 + (v.y1 - v.y0) * 0.04, int(v.y0), C.ZWART, 2)
    v.tekst(v.x1 - (v.x1 - v.x0) * 0.08, v.y1 - (v.y1 - v.y0) * 0.01, int(v.x1), C.ZWART, 2)
lo = min(min(Wp), min(Ws)) - 5; hi = max(max(Wp), max(Ws)) + 5
C.tweeluik('3148_restklassewandeling', teken, (0, 3000, lo, hi), (0, 150, -22, 12), W=900, H=600, r_uit=1, r_in=3.5)
print('klaar', round(time.time() - T0, 2), 's')
