"""31-04 Riemann–Siegel Z(t) als gekleurde strook met de nulpunten zwart; daaronder de dichtheid van nulpunten per
eenheid t (theorie: ln(t/2π)/2π, Riemann 1859 / von Mangoldt 1905) en de dichtheid van priemen per eenheid x
(theorie: 1/ln x, Gauss/PNT): de ene groeit, de andere krimpt logaritmisch (gemiddelde afstanden 2π/ln(t/2π) en ln x).
Inzoom: Z(t) als kromme met nulpunten en Gram-punten (Gram 1903, wet van Gram)."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C, r31_zeta as Zt
from r31_paneel import Paneel
t0 = time.time(); TMAX = 240.0; mN = C.mN
G = Zt.nulpunten(TMAX); GR = [g for g in Zt.gram(130) if g <= TMAX]
P = [2] + C.PR
def dichtheid_nul(t, w=20): return sum(1 for g in G if t - w / 2 < g <= t + w / 2) / w
def dichtheid_pr(x, w=400): return sum(1 for p in P if x - w / 2 < p <= x + w / 2) / w
# metingen
d_nul = dichtheid_nul(230, 20); th_nul = math.log(230 / (2 * math.pi)) / (2 * math.pi)
d_pr = sum(1 for p in P if p > mN - 1000) / 1000; th_pr = 1 / math.log(mN - 500)
# wet van Gram: precies één nulpunt per Gram-interval (g_{n-1}, g_n]
ok = 0; tot = 0
for i in range(1, len(GR)):
    k = sum(1 for g in G if GR[i - 1] < g <= GR[i]); tot += 1; ok += (k == 1)
print(f'nulpuntdichtheid rond t=230: {d_nul:.3f}/eenheid (theorie {th_nul:.3f}); priemdichtheid rond x={mN-500}: {d_pr:.4f} (theorie 1/ln x = {th_pr:.4f})')
print(f'wet van Gram: {ok}/{tot} Gram-intervallen tot t={TMAX:.0f} bevatten precies één nulpunt; gem. nulpuntafstand laatste 20: {(G[-1]-G[-21])/20:.3f} (theorie 2π/ln(t/2π) = {2*math.pi/math.log(G[-1]/(2*math.pi)):.3f})')
ROOD = (214, 39, 40); BLAUW = (31, 119, 180); ORANJE = C.KLEUR[5]; GRIJS = (160, 160, 160)
def meng(c, f): return tuple(int(255 + (ci - 255) * f) for ci in c)
def strook(img, Y0, Y1, ta, tb):
    for X in range(900):
        t = ta + (tb - ta) * X / 899
        if t < 2: continue
        z = Zt.Z(t); f = min(abs(z) / 3.0, 1.0) ** 0.7
        img.rect(X, Y0, X + 1, Y1, meng(ROOD if z > 0 else BLAUW, f))
    A = Paneel(img, 0, Y0, 900, Y1, ta, tb, 0, 1)
    for g in G: A.lijn(g, 0, g, 1, C.ZWART, 2)
    A.rand(); return A
def uit(img):
    A = strook(img, 0, 200, 0, TMAX); A.xas(40, label=True)
    B = Paneel(img, 0, 200, 900, 520, 0, TMAX, 0, 0.7); B.xas(40); B.yas(0.1)
    ts = [12 + i * 0.5 for i in range(int((TMAX - 22) / 0.5))]
    B.kromme(ts, [math.log(t / (2 * math.pi)) / (2 * math.pi) for t in ts], ORANJE, 2)
    for t in range(14, int(TMAX) - 9, 2): B.stip(t, dichtheid_nul(t), 3, C.ZWART)
    B.rand()
    Cc = Paneel(img, 0, 520, 900, 900, 0, mN, 0, 0.25); Cc.xas(4000); Cc.yas(0.05)
    xs = [10 + i * 20 for i in range(int(mN / 20))]
    Cc.kromme(xs, [1 / math.log(x) for x in xs], ORANJE, 2)
    for x in range(200, mN - 199, 100): Cc.stip(x, dichtheid_pr(x), 3, C.ZWART)
    for p in P: Cc.lijn(p, 0, p, 0.01, GRIJS)
    Cc.rand(); return A, Cc
def inz(img, ta, tb):
    A = Paneel(img, 0, 0, 900, 520, ta, tb, -6, 6); A.xas(5); A.yas(2); A.lijn(ta, 0, tb, 0, GRIJS)
    ts = [ta + (tb - ta) * i / 1200 for i in range(1201)]; A.kromme(ts, [Zt.Z(t) for t in ts], BLAUW, 2)
    for g in G: A.stip(g, 0, 5, C.ZWART)
    for g in GR: A.lijn(g, -6, g, -5.3, ORANJE, 3)
    A.rand()
    Cc = Paneel(img, 0, 520, 900, 900, 0, 2000, 0, 0.35); Cc.xas(250); Cc.yas(0.05)
    xs = [10 + i * 5 for i in range(398)]; Cc.kromme(xs, [1 / math.log(x) for x in xs], ORANJE, 2)
    for x in range(50, 1960, 10): Cc.stip(x, dichtheid_pr(x, 100), 3, C.ZWART)
    for p in P: Cc.lijn(p, 0, p, 0.012, GRIJS, 2)
    Cc.rand()
img = C.Img(900, 900); A, Cc = uit(img); A.kader(100, 140, 0, 1); Cc.kader(0, 2000, 0, 0.25); img.save(C.OUT + '3104_hardy_uit.png')
img = C.Img(900, 900); inz(img, 100, 140); img.save(C.OUT + '3104_hardy_in.png')
print('tijd', round(time.time() - t0, 1), 's')
