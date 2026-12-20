"""31-05 Möbius-raster: n op (n mod 30, n div 30), kleur μ(n) ∈ {−1, 0, +1} (Möbius 1832); priemen (μ = −1) fel rood,
lijstgetallen (oneven pq, μ = +1, Ω = 2) fel blauw; overige μ = −1 lichtrood, μ = +1 lichtblauw, μ = 0 grijs.
Mertens-functie M(x) = Σ μ(n) als controle (Mertens 1897)."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
t0 = time.time(); mN = C.mN; K = 30
mu = [0] * (mN + 1)
for n in range(1, mN + 1): mu[n] = C.mobius(n)
plus = sum(1 for n in range(1, mN + 1) if mu[n] == 1); minus = sum(1 for n in range(1, mN + 1) if mu[n] == -1)
M = sum(mu[1:]); vrij = plus + minus
lijst = set(C.SEMD); P = C.PRS | {2}
even_semi = sum(1 for n in range(4, mN + 1, 2) if mu[n] == 1 and C.Omega(n) == 2)
print(f'n ≤ {mN}: μ=+1: {plus}, μ=−1: {minus}, μ=0: {mN - vrij}; kwadraatvrij-aandeel {vrij/mN:.4f} (6/π² = {6/math.pi**2:.4f}); M({mN}) = {M}, M/√x = {M/math.sqrt(mN):.3f}')
print(f'lijst (oneven pq) = {len(lijst)} van de {plus} getallen met μ=+1 ({len(lijst)/plus:.3f}); even semipriemen 2q: {even_semi}; priemen {len(P)} van {minus} met μ=−1 ({len(P)/minus:.3f})')
ROOD = C.KLEUR[3]; BLAUW = C.KLEUR[13]; LROOD = (245, 190, 190); LBLAUW = (190, 212, 240); GRIJS = (225, 225, 220)
def kleur(n):
    if n in P: return ROOD
    if n in lijst: return BLAUW
    return {1: LBLAUW, -1: LROOD, 0: GRIJS}[mu[n]]
def teken(img, box, uit):
    xa, xb, ya, yb = box
    A = Paneel(img, 0, 0, 900, 900, xa, xb, ya, yb)
    for n in range(1, mN + 1):
        r, c = divmod(n, K)
        if ya - 1 <= r <= yb and A.binnen(c, r): A.vak(c, r, 1, 1, kleur(n)) if uit else A.vak(c + 0.04, r + 0.04, 0.92, 0.92, kleur(n))
    if not uit:
        for r in range(int(ya), int(yb) + 1):
            for c in range(K):
                n = r * K + c
                if n > 0 and A.binnen(c, r): A.tekst(c + 0.08, r + 0.9, str(n), (60, 60, 60), 1)
    A.rand(); return A
box_uit = (0, K, 0, 523); box_in = (0, K, 0, 30)
img = C.Img(900, 900); A = teken(img, box_uit, True); A.kader(*box_in); img.save(C.OUT + '3105_mobius_uit.png')
img = C.Img(900, 900); teken(img, box_in, False); img.save(C.OUT + '3105_mobius_in.png')
print('tijd', round(time.time() - t0, 1), 's')
