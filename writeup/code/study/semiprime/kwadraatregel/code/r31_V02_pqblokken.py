"""31V02: dezelfde telvariantie in (p,q)-coördinaten met vierkante blokken [p0,p0+L)×[q0,q0+L), L = 4…40, niet-overlappend,
12 toevallige verschuivingen, blok geheel in het veld (p ≥ 3, q > p, pq ≤ m_N). Hier is N = X·Y exact: X = priemen in het p-interval,
Y = priemen in het q-interval. Toets: factoriseert de variantie? Met E_X = Σ d(p), E_Y = Σ d(q) (gladde priemdichtheid) geldt exact
N − E_X E_Y = (X−E_X)E_Y + (Y−E_Y)E_X + (X−E_X)(Y−E_Y); bij onafhankelijke X, Y verdwijnen de kruistermen en
F₂D = Σ(N−E)²/ΣE ≈ [Σ(F_X E_X E_Y² + F_Y E_Y E_X² + F_X F_Y E_X E_Y)]/ΣE_X E_Y met F_X, F_Y de 1D-Fano-factoren van priemtellingen
in intervallen van lengte L (Gallagher 1976: Poisson op schaal λ ln x; Montgomery–Soundararajan 2004: sub-Poisson daarboven; het wiel mod 2·3·5)."""
import sys, math, time, random
sys.path.insert(0, 'code'); rnd = random.Random(31)
import r31_common as C, r31_V_dicht as D
from r31_paneel import Paneel
C.FONT.setdefault('x', '000101010101000')
T0 = time.time()
print(D.info())
def pr(x): return x in C.PRS
def cellen(p0, q0, L):
    return [(p, q) for p in range(p0 | 1, p0 + L, 2) for q in range(q0 | 1, q0 + L, 2)]
def in_veld(p0, q0, L): return p0 >= 3 and q0 >= p0 + L and (p0 + L - 1) * (q0 + L - 1) <= C.mN
def blokken(L, off):
    out = []
    for p0 in range(off[0], 140, L):
        for q0 in range(off[1], 600, L):
            if in_veld(p0, q0, L): out.append((p0, q0))
    return out
def meet(p0, q0, L):
    ps = range(p0 | 1, p0 + L, 2); qs = range(q0 | 1, q0 + L, 2)
    X = sum(1 for p in ps if pr(p)); Y = sum(1 for q in qs if pr(q)); EX = sum(D.d(p) for p in ps); EY = sum(D.d(q) for q in qs)
    E = sum(D.rho((p + q) // 2, (q - p) // 2) for p in ps for q in qs)
    return X, Y, EX, EY, X * Y, E
RES = {}
print(' L  blokken  <N>   <X>  <Y>   F2D   ±sd   F_X   F_Y   F_voorsp  F2D(E=EXEY)  kruis')
for L in range(4, 41, 2):
    offs = [(rnd.randrange(L), rnd.randrange(L)) for _ in range(12)]
    F2, F2b, rij = [], [], []
    for off in offs:
        bl = [meet(p0, q0, L) for p0, q0 in blokken(L, off)]
        if len(bl) < 2: continue
        F2.append(sum((n - e) ** 2 for X, Y, EX, EY, n, e in bl) / sum(e for *_, e in bl))
        F2b.append(sum((n - EX * EY) ** 2 for X, Y, EX, EY, n, e in bl) / sum(EX * EY for X, Y, EX, EY, n, e in bl))
        rij += bl
    if not rij: continue
    m = len(F2); F = sum(F2) / m; sd = math.sqrt(sum((x - F) ** 2 for x in F2) / (m - 1))
    FX = sum((X - EX) ** 2 for X, Y, EX, EY, n, e in rij) / sum(EX for X, Y, EX, EY, n, e in rij)
    FY = sum((Y - EY) ** 2 for X, Y, EX, EY, n, e in rij) / sum(EY for X, Y, EX, EY, n, e in rij)
    sE = sum(EX * EY for X, Y, EX, EY, n, e in rij)
    Fv = sum(FX * EX * EY * EY + FY * EY * EX * EX + FX * FY * EX * EY for X, Y, EX, EY, n, e in rij) / sE
    kruis = sum(2 * (X - EX) * EY * (Y - EY) * EX for X, Y, EX, EY, n, e in rij) / sE
    RES[L] = dict(n=len(rij) / m, N=sum(n for *_, n, e in rij) / len(rij), X=sum(X for X, *_ in rij) / len(rij), Y=sum(r[1] for r in rij) / len(rij),
                  F=F, sd=sd, FX=FX, FY=FY, Fv=Fv, Fb=sum(F2b) / m, kruis=kruis)
    r = RES[L]
    print(f'{L:2d}  {r["n"]:6.1f}  {r["N"]:5.1f}  {r["X"]:4.1f} {r["Y"]:4.1f}  {F:5.2f}  {sd:4.2f}  {FX:5.2f} {FY:5.2f}   {Fv:5.2f}     {r["Fb"]:5.2f}      {kruis:5.2f}')
Ls = sorted(RES)
print(f'gemiddeld over L: F2D = {sum(RES[L]["F"] for L in Ls) / len(Ls):.2f}, voorspeld uit factorisatie {sum(RES[L]["Fv"] for L in Ls) / len(Ls):.2f}, '
      f'F_X = {sum(RES[L]["FX"] for L in Ls) / len(Ls):.2f}, F_Y = {sum(RES[L]["FY"] for L in Ls) / len(Ls):.2f}; '
      f'F2D/F_voorsp per L: min {min(RES[L]["F"] / RES[L]["Fv"] for L in Ls):.2f} max {max(RES[L]["F"] / RES[L]["Fv"] for L in Ls):.2f}')
# ---------------------------------------------------------------- beelden
RO = (214, 39, 40); BL = (31, 119, 180); GN = (44, 160, 44); GR = (120, 120, 120); ZW = C.ZWART
W, H = 900, 700; img = C.Img(W, H, C.WIT)
P1 = Paneel(img, 50, 30, 450, 400, 2, 42, 0, 2.0); P1.rand(); P1.xas(10); P1.yas(0.5)
P1.lijn(2, 1, 42, 1, GR, 2)
for L in Ls: P1.lijn(L, max(0, RES[L]['F'] - RES[L]['sd']), L, min(2, RES[L]['F'] + RES[L]['sd']), (240, 170, 170))
P1.kromme(Ls, [RES[L]['Fv'] for L in Ls], ZW, 2); P1.kromme(Ls, [RES[L]['F'] for L in Ls], RO)
P1.kromme(Ls, [RES[L]['FX'] for L in Ls], BL); P1.kromme(Ls, [RES[L]['FY'] for L in Ls], GN)
for L in Ls: P1.stip(L, RES[L]['F'], 4, RO); P1.stip(L, RES[L]['FX'], 3, BL); P1.stip(L, RES[L]['FY'], 3, GN)
# paneel 2: <X>, <Y> tegen L en de drie termen van de voorspelling (aandeel)
P2 = Paneel(img, 480, 30, 880, 400, 2, 42, 0, 11); P2.rand(); P2.xas(10); P2.yas(2)
P2.kromme(Ls, [RES[L]['X'] for L in Ls], BL, 2); P2.kromme(Ls, [RES[L]['Y'] for L in Ls], GN, 2); P2.kromme(Ls, [math.sqrt(RES[L]['N']) for L in Ls], RO)
for L in Ls: P2.stip(L, RES[L]['X'], 3, BL); P2.stip(L, RES[L]['Y'], 3, GN); P2.stip(L, math.sqrt(RES[L]['N']), 3, RO)
# paneel 3: (q,p)-veld met blokken L = 20
L0 = 20; bl0 = blokken(L0, (3, 1))
def kl(X, Y, EX, EY, n, e):
    z = (n - e) / math.sqrt(e); t = max(-1.0, min(1.0, z / 3))
    return (int(255 - 100 * -t), int(255 - 180 * -t), 255) if t < 0 else (255, int(255 - 160 * t), int(255 - 200 * t))
def veld(P, fijn):
    for p0, q0 in bl0:
        r = meet(p0, q0, L0); P.vak(q0, p0, L0, L0, kl(*r))
    if fijn:
        for p in range(int(P.y0) | 1, int(P.y1) + 1, 2):
            if pr(p): P.vak(P.x0, p - .5, P.x1 - P.x0, 1, (225, 225, 215))
        for q in range(int(P.x0) | 1, int(P.x1) + 1, 2):
            if pr(q): P.vak(q - .5, P.y0, 1, P.y1 - P.y0, (225, 225, 215))
    for a, b, m, p, q in C.S:
        if P.binnen(q, p): P.stip(q, p, 3.5 if fijn else 1.2, ZW if fijn else C.kleur(p))
    for p0, q0 in bl0:
        if not P.binnen(q0 + L0 / 2, p0 + L0 / 2): continue
        X, Y, EX, EY, n, e = meet(p0, q0, L0)
        P.kader(q0, q0 + L0, p0, p0 + L0, (150, 150, 150)) if fijn else None
        if fijn:
            P.tekst(q0 + 6, p0 + 13, f'{X}x{Y}', ZW, 3); P.tekst(q0 + 6, p0 + 8, f'{n}', RO, 3); P.tekst(q0 + 6, p0 + 4, f'{e:.1f}', BL, 2)
        else: P.tekst(q0 + 3, p0 + L0 - 3, str(n), ZW, 1)
P3 = Paneel(img, 50, 430, 880, 690, 0, 520, 0, 140); P3.rand()
veld(P3, False); P3.xas(100); P3.yas(50); ZOOM = (100, 185, 20, 105); P3.kader(*ZOOM)
img.save(C.OUT + '31V02_pqblokken_uit.png')
img2 = C.Img(900, 900, C.WIT); P = Paneel(img2, 0, 0, 900, 900, *ZOOM); veld(P, True); P.xas(20); P.yas(20)
img2.save(C.OUT + '31V02_pqblokken_in.png')
print('klaar', round(time.time() - T0, 1), 's')
