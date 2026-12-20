"""31-01 zeta-nulpunten als stippen (gamma_k, k) met de Riemann–von Mangoldt-kromme, en daaronder pi(x) en li(x)
met het verschil pi(x) - li(x). Zuivere Python; nulpunten via Riemann–Siegel / Euler–Maclaurin (r31_zeta)."""
import math, time, sys, os
sys.path.insert(0, 'code'); import r31_common as C, r31_zeta as Zt
from r31_paneel import Paneel
t0 = time.time()
G = Zt.nulpunten(240.0)                                   # 102 nulpunten
def li(x):
    L = math.log(x); s = 0.5772156649015329 + math.log(L); term = 1.0
    for k in range(1, 200):
        term *= L / k; s += term / k
        if term / k < 1e-14: break
    return s
P = [2] + C.PR; mN = C.mN
pi_x = {}; cnt = 0
for p in P: cnt += 1; pi_x[p] = cnt
# metingen
S_max = max(abs(k + 0.5 - Zt.N_glad(g)) for k, g in enumerate(G))        # |S(T)| ~ |k - 1/2 - N_glad| op nulpunt k (1-based k+1 → k+1-1/2)
S_max = max(abs((k + 1) - 0.5 - Zt.N_glad(g)) for k, g in enumerate(G))
dlast = len(P) - li(mN)
dmin = min(pi_x[p] - li(p) for p in P)
print(f'nulpunten tot 240: {len(G)}  (N_glad(240) = {Zt.N_glad(240):.2f});  gamma_1 = {G[0]:.9f}, gamma_2 = {G[1]:.9f}')
print(f'max |S(T)| over de nulpunten: {S_max:.3f};  pi({mN}) = {len(P)}, li = {li(mN):.1f}, verschil = {dlast:.1f}, min(pi-li) = {dmin:.1f}')
ROOD = (200, 40, 40); ORANJE = C.KLEUR[5]; BLAUW = C.KLEUR[13]
def teken(img, boxen, r, uit):
    """boxen: [(t0,t1,k0,k1) nulpuntenvenster, (x0,x1,y0,y1) venster voor pi-li]."""
    (ta, tb, ka, kb), (xa, xb, ya, yb) = boxen
    A = Paneel(img, 0, 0, 900, 450, ta, tb, ka, kb)
    A.xas(10 if tb - ta <= 60 else 40); A.yas(5 if kb - ka <= 30 else 20)
    ts = [ta + (tb - ta) * i / 600 for i in range(601)]; A.kromme(ts, [Zt.N_glad(max(t, 3)) for t in ts], ORANJE, 2)
    for k, g in enumerate(G): A.stip(g, k + 1, r, C.ZWART)
    A.rand()
    xs = [max(xa, 2) + (xb - max(xa, 2)) * i / 600 for i in range(601)]
    if uit:      # middenpaneel: pi(x) en li(x) zelf
        B = Paneel(img, 0, 450, 900, 700, xa, xb, 0, 1900); B.xas(4000); B.yas(500)
        B.kromme(xs, [li(x) for x in xs], ORANJE, 2); B.trap(P, [pi_x[p] for p in P], C.ZWART); B.rand()
    B2 = Paneel(img, 0, 700 if uit else 450, 900, 900, xa, xb, ya, yb)
    B2.xas(4000 if uit else 500); B2.yas(10 if uit else 5)
    B2.trap(P, [pi_x[p] - li(p) for p in P], BLAUW, 1 if uit else 2); B2.rand()
    return A, B2
box_uit = [(0, 240, 0, 105), (0, mN, -45, 2)]; box_in = [(150, 200, 56, 80), (0, 3000, -22, 2)]
img = C.Img(900, 900); A, B2 = teken(img, box_uit, 2.5, True); A.kader(*box_in[0]); B2.kader(*box_in[1]); img.save(C.OUT + '3101_nulpunten_uit.png')
img = C.Img(900, 900); teken(img, box_in, 5, False); img.save(C.OUT + '3101_nulpunten_in.png')
print('tijd', round(time.time() - t0, 1), 's')
