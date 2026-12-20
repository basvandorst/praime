"""32-33 Gladde trap N_X(t): priemen bouwen de nulpunttelling van ζ.
N_X(t) = θ(t)/π + 1 − (1/π) Σ_{n≤X} Λ(n) w(ln n/ln X) sin(t ln n)/(√n ln n), een gladde benadering van de
exacte telfunctie N(t) = #{γ ≤ t}. Hoe groter X, hoe scherper de treden; de echte nulpunten liggen op het
midden (k−½) van elke trede. Weil's expliciete formule; drempel X ≳ 1,6√(t/2π) (hier t ≤ 100, X = 30 volstaat al).
Fejér-gewicht w(u) = ½(1+cos πu)."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
import r32_lfunc as Lf
import r31_zeta as RZ
from r31_paneel import Paneel
t0 = time.time()
gam = [g for g in RZ.nulpunten(tmax=100.0, stap=0.02) if g > 10]    # echte nulpunten
def terms(X):
    out = []
    for p in C.priemen(X):
        q = p; k = 1
        while q <= X: out.append((q, math.log(p), k * math.log(p))); q *= p; k += 1
    return out
TM = {X: terms(X) for X in (30, 100, 300)}
def NX(t, X):
    lnX = math.log(X); s = 0.0
    for (n, lp, lnn) in TM[X]:
        u = lnn / lnX; w = 0.5 * (1 + math.cos(math.pi * u))
        s += lp * w * math.sin(t * lnn) / (math.sqrt(n) * lnn)
    return RZ.theta(t) / math.pi + 1 - s / math.pi
def Nsmooth(t): return RZ.theta(t) / math.pi + 1

# ---- controlemeting: rms(N_X(γ_k) − (k−½)) ----
for X in (30, 100, 300):
    rms = math.sqrt(sum((NX(g, X) - (k + 0.5)) ** 2 for k, g in enumerate(gam)) / len(gam))
    print(f'X={X:3d}: {len([1 for n,_,_ in TM[X]])} priemmachten, rms(N_X(γ)−(k−½)) = {rms:.4f}')
print(f'{len(gam)} nulpunten in (10,100]; (repo: 25 priemen<100 → rms 6,7·10⁻⁵ met optimaal gewicht)')

# ---- beeld ----
COL = {30: (200, 170, 90), 100: (70, 150, 70), 300: (31, 119, 180)}
RED = (200, 40, 40)
def paneel(img, box, t0v, t1v, y0, y1, ystap, dots=4):
    A = Paneel(img, *box, t0v, t1v, y0, y1)
    A.yas(ystap); A.xas(10.0, label=True)
    ts = [t0v + (t1v - t0v) * i / 1200 for i in range(1201)]
    A.kromme(ts, [Nsmooth(t) for t in ts], (170, 170, 170), 1)     # θ/π+1
    for X in (30, 100, 300):
        A.kromme(ts, [NX(t, X) for t in ts], COL[X], 2 if X == 300 else 1)
    for k, g in enumerate(gam):                                    # nulpunten op (γ, k−½)
        if t0v <= g <= t1v: A.stip(g, k + 0.5, dots, RED)
    A.rand(); return A

img = C.Img(900, 900)
A = paneel(img, (60, 20, 880, 880), 10, 100, 0, 29.5, 5.0, dots=3)
A.kader(47, 62, 10.5, 19.5)
img.save(C.OUT + '3233_gladtrap_uit.png')

img = C.Img(900, 900)
B = paneel(img, (60, 20, 880, 880), 47, 62, 10.5, 19.5, 2.0, dots=6)
img.save(C.OUT + '3233_gladtrap_in.png')
print('tijd', round(time.time() - t0, 1), 's')
