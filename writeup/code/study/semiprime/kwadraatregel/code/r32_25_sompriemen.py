"""32-25 Som van priemen onder x benadert pi(x^2): twee treden-grafieken op dubbele log-as,
S(x) = som_{p<=x} p en pi(x^2), die bijna samenvallen want som_{p<=x} p ~ x^2/(2 ln x) ~ pi(x^2) (PGS).
x <= 3000, x^2 <= 9*10^6, een zeef. Inzet: de ratio S(x)/pi(x^2) - 1 tegen x (naar 0). FACTS 19. Zuivere Python."""
import math, time, sys, os, bisect
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
XM = 3000; N = XM * XM                                        # x <= 3000, x^2 <= 9*10^6
def zeef(M):
    s = bytearray([1]) * (M + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(M) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, M + 1, i)))
    return s
Z = zeef(N)
P = [i for i in range(2, N + 1) if Z[i]]                      # alle priemen tot 9*10^6
print(f'zeef tot {N}: {len(P)} priemen  ({time.time() - t0:.1f} s)')
# prefixsom van de priemen (voor S(x) = som_{p<=x} p), en pi via bisect in P
PS = [0]
for p in P: PS.append(PS[-1] + p)
def Spriem(x): return PS[bisect.bisect_right(P, x)]           # som_{p<=x} p
def pi(y): return bisect.bisect_right(P, y)                   # pi(y), y <= 9*10^6
# series: x van 2..3000 (fijn genoeg voor de treden; we tekenen punten op log-log)
XS = list(range(2, XM + 1))
S_ = [Spriem(x) for x in XS]; PI_ = [pi(x * x) for x in XS]
# metingen op ronde machten en bij x = 3000
print('x : som_{p<=x} p  vs  pi(x^2)  (ratio)')
for x in (10, 30, 100, 300, 1000, 3000):
    s = Spriem(x); q = pi(x * x); print(f'  {x:>4}: {s:>12}  {q:>10}   ratio {s / q:.5f}')
s3 = Spriem(3000); p3 = pi(9000000)
print(f'som_(p<=3000) p = {s3}, pi(9*10^6) = {p3}, ratio - 1 = {s3 / p3 - 1:+.4f}  (vgl. FACTS: bij 10^8 ~ 10^-4)')
# tekening: log10(x) horizontaal, log10(waarde) verticaal; twee series bijna op elkaar
BLAUW = C.KLEUR[13]; ORANJE = C.KLEUR[5]; ROOD = (200, 40, 40); GRIJS = (150, 150, 160)
def teken(img, box, r_, uit):
    xa, xb, ya, yb = box
    A = Paneel(img, 0, 0, 900, 900, xa, xb, ya, yb); A.xas(0.5); A.yas(1.0)
    for x, s, q in zip(XS, S_, PI_):
        lx = math.log10(x)
        if not (xa <= lx <= xb): continue
        A.stip(lx, math.log10(q), r_ + 0.8, ORANJE)           # pi(x^2) eronder
        A.stip(lx, math.log10(s), r_, BLAUW)                  # S(x) erbovenop
    A.rand()
    if uit:                                                    # inzet: ratio - 1 tegen log10 x (naar 0)
        R = Paneel(img, 560, 560, 885, 885, math.log10(2), math.log10(XM), -0.02, 0.26)
        R.img.rect(560, 560, 885, 885, (250, 250, 248)); R.xas(1.0, label=False); R.yas(0.1)
        R.lijn(math.log10(2), 0, math.log10(XM), 0, ROOD, 1)
        xs = [math.log10(x) for x in XS]; ys = [s / q - 1 for s, q in zip(S_, PI_)]
        R.kromme(xs, ys, BLAUW, 2); R.rand(); R.tekstpx(6, 6, '100', C.ZWART, 2)
    return A
box_uit = (math.log10(2), math.log10(XM), 0.0, 7.2)
box_in = (3.30, math.log10(XM), 5.56, 5.80)                   # inzoom op de staart: de treden samen, orange net boven blauw
img = C.Img(900, 900); A = teken(img, box_uit, 1.0, True); A.kader(*box_in); img.save(C.OUT + '3225_sompriemen_uit.png')
img = C.Img(900, 900); teken(img, box_in, 2.5, False); img.save(C.OUT + '3225_sompriemen_in.png')
print('tijd', round(time.time() - t0, 1), 's')
