"""31-08 priemen en lijstgetallen op de eenheidscirkel: hoek 2π n α voor α = ln 2, √2, 1/ln 2; straal groeit met de
rangorde (spiraal van binnen naar buiten). Weyl 1916 (gelijkverdeling nα mod 1), Vinogradov 1937 (ook pα mod 1 voor
priemen). Meting: Weyl-som |Σ e^{2πi n α}|/N en sterdiscrepantie D_N tegen de toevalsmaat 1/√N."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
ALFA = [('ln2', math.log(2)), ('sqrt2', math.sqrt(2)), ('1/ln2', 1 / math.log(2))]
P = C.PR; Sm = [r[2] for r in C.S]
def weyl(ns, a):
    N = len(ns); re = sum(math.cos(2 * math.pi * n * a) for n in ns); im = sum(math.sin(2 * math.pi * n * a) for n in ns)
    return math.hypot(re, im) / N
def discrepantie(ns, a):
    f = sorted((n * a) % 1 for n in ns); N = len(f)
    return max(max((i + 1) / N - x, x - i / N) for i, x in enumerate(f))
print('        N      Weyl-som    D_N      1/sqrt N')
for naam, a in ALFA:
    for lab, ns in (('priemen', P), ('lijst', Sm)):
        print(f'{naam:6s} {lab:8s} {len(ns):5d}  {weyl(ns, a):.4f}  {discrepantie(ns, a):.4f}  {1/math.sqrt(len(ns)):.4f}')
NOEMER = {'ln2': 13, 'sqrt2': 70, '1/ln2': 9}          # kettingbreukbenaderingen 9/13, 99/70, 13/9 → spaken
for naam, a in ALFA:
    d = NOEMER[naam]; kp = len({p % d for p in P}); ks = len({m % d for m in Sm})
    print(f'{naam:6s}: d·α = {d*a:.4f} ≈ {round(d*a)} → {d} spaken; bezet door priemen {kp}/{d}, door lijst {ks}/{d}')
print(f'controle α = 1/6, priemen: Weyl-som {weyl(P, 1/6):.3f}, D_N {discrepantie(P, 1/6):.3f} (niet gelijkverdeeld: slechts hoeken 1/6 en 5/6)')
ZWART = C.ZWART; GRIJS = (190, 190, 185)
def punt(k, N, n, a):
    r = 0.35 + 0.6 * k / (N - 1); th = 2 * math.pi * n * a
    return r * math.cos(th), r * math.sin(th)
def paneel(img, X0, Y0, X1, Y1, box, ns, a, r, kleurf):
    xa, xb, ya, yb = box
    A = Paneel(img, X0, Y0, X1, Y1, xa, xb, ya, yb)
    for rr in (0.35, 0.95):
        pts = [(rr * math.cos(2 * math.pi * i / 400), rr * math.sin(2 * math.pi * i / 400)) for i in range(401)]
        A.kromme([p[0] for p in pts], [p[1] for p in pts], GRIJS)
    N = len(ns)
    for k, n in enumerate(ns): x, y = punt(k, N, n, a); A.stip(x, y, r, kleurf(n))
    A.rand(); return A
box = (-1, 1, -1, 1); box_in = (0.3, 1.0, -0.35, 0.35)
img = C.Img(900, 600); A = None
for j, (naam, a) in enumerate(ALFA):
    Ap = paneel(img, 300 * j, 0, 300 * j + 300, 300, box, P, a, 1, lambda n: ZWART)
    As = paneel(img, 300 * j, 300, 300 * j + 300, 600, box, Sm, a, 1, lambda n: C.kleur(C.SEMD[n][3]))
    if j == 1: A = Ap
A.kader(*box_in); img.save(C.OUT + '3108_weyl_uit.png')
img = C.Img(900, 900); A = Paneel(img, 0, 0, 900, 900, *box_in)
laatste = {}
for k, p in enumerate(P):                       # verbind opeenvolgende priemen in dezelfde restklasse mod 70: de spaken
    x, y = punt(k, len(P), p, ALFA[1][1]); c = p % 70
    if c in laatste: A.lijn(*laatste[c], x, y, GRIJS)
    laatste[c] = (x, y)
paneel(img, 0, 0, 900, 900, box_in, P, ALFA[1][1], 4, lambda n: ZWART); img.save(C.OUT + '3108_weyl_in.png')
print('tijd', round(time.time() - t0, 1), 's')
