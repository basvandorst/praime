"""31-06 Liouville-wandeling L(n) = Σ λ(k) (Pólya 1919: L(n) ≤ 0 voor 2 ≤ n < 906 150 257, Haselgrove 1958)
naast de Mertens-functie M(n) = Σ μ(k); de 3000 lijstgetallen zijn opwaartse stappen (λ = μ = +1), priemen neerwaartse."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
t0 = time.time(); mN = C.mN
lam = [0] * (mN + 1); mu = [0] * (mN + 1)
for n in range(1, mN + 1): lam[n] = -1 if C.Omega(n) % 2 else 1; mu[n] = C.mobius(n)
L = [0] * (mN + 1); M = [0] * (mN + 1)
for n in range(1, mN + 1): L[n] = L[n - 1] + lam[n]; M[n] = M[n - 1] + mu[n]
lijst = set(C.SEMD); P = C.PRS | {2}
Lmin = min(L[2:]); nmin = L.index(Lmin); Lmax = max(L[2:])
op = sum(1 for n in range(2, mN + 1) if lam[n] == 1)
print(f'L({mN}) = {L[mN]}, min L = {Lmin} bij n = {nmin}, max L(n≥2) = {Lmax} (Pólya: ≤ 0 houdt); L/√x = {L[mN]/math.sqrt(mN):.3f}')
print(f'M({mN}) = {M[mN]}, max |M(x)|/√x = {max(abs(M[n])/math.sqrt(n) for n in range(2, mN+1)):.3f}; lijstgetallen = {len(lijst)} van de {op} opwaartse stappen van L ({len(lijst)/op:.3f})')
ZWART = C.ZWART; BLAUW = C.KLEUR[13]; ROOD = C.KLEUR[3]; GRIJS = (160, 160, 160); LGRIJS = (205, 205, 200)
def teken(img, box, uit):
    xa, xb, ya, yb = box
    A = Paneel(img, 0, 0, 900, 900, xa, xb, ya, yb); A.xas(2000 if uit else 50); A.yas(20 if uit else 5)
    A.lijn(xa, 0, xb, 0, GRIJS)
    xs = [max(xa, 1) + (xb - max(xa, 1)) * i / 600 for i in range(601)]
    A.kromme(xs, [-math.sqrt(x) for x in xs], LGRIJS, 1); A.kromme(xs, [math.sqrt(x) for x in xs], LGRIJS, 1)
    ns = list(range(max(int(xa), 1), int(xb) + 1))
    A.trap(ns, [M[n] for n in ns], (120, 90, 170), 1 if uit else 2)
    A.trap(ns, [L[n] for n in ns], ZWART, 1 if uit else 2)
    h = (yb - ya) * 0.02
    for n in ns:
        if n in lijst:
            if uit: A.lijn(n, yb - h, n, yb, BLAUW)
            else: A.stip(n, L[n], 5, BLAUW)
        elif n in P and not uit: A.stip(n, L[n], 4, ROOD)
    A.rand(); return A
box_uit = (0, mN, -170, 60); box_in = (0, 500, -32, 8)
img = C.Img(900, 900); A = teken(img, box_uit, True); A.kader(*box_in); img.save(C.OUT + '3106_liouville_uit.png')
img = C.Img(900, 900); teken(img, box_in, False); img.save(C.OUT + '3106_liouville_in.png')
print('tijd', round(time.time() - t0, 1), 's')
