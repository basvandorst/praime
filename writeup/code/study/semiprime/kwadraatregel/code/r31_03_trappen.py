"""31-03 Chebyshev-trap psi(x) en de semipriemtrap S(x) (aantal lijstgetallen ≤ x) naast elkaar, met hun hoofdtermen
x (Chebyshev/PNT) en x ln ln x / ln x (Landau 1909), plus de verfijnde term (x/ln x)(ln ln x + M) − π(x/2) − π(√x)."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
t0 = time.time(); mN = C.mN; MERT = 0.2614972128476428
Lam = [0.0] * (mN + 1)
for n in range(2, mN + 1):
    p = C.spf[n]; m = n
    while m % p == 0: m //= p
    if m == 1: Lam[n] = math.log(p)
psi = [0.0] * (mN + 1)
for n in range(1, mN + 1): psi[n] = psi[n - 1] + Lam[n]
inS = [0] * (mN + 1)
for r in C.S: inS[r[2]] = 1
Scum = [0] * (mN + 1)
for n in range(1, mN + 1): Scum[n] = Scum[n - 1] + inS[n]
pi_cum = [0] * (mN + 1)
for n in range(2, mN + 1): pi_cum[n] = pi_cum[n - 1] + (1 if C.spf[n] == n else 0)
def H1(x): return x * math.log(math.log(x)) / math.log(x) if x > 3 else 0.0
def H2(x):
    """Landau met Mertens-constante, zonder de even semipriemen 2q (π(x/2) − 1) en zonder kwadraten p² (π(√x))."""
    if x < 9: return 0.0
    return x / math.log(x) * (math.log(math.log(x)) + MERT) - (pi_cum[int(x / 2)] - 1) - pi_cum[int(math.isqrt(int(x)))]
print(f'psi({mN})/{mN} = {psi[mN]/mN:.4f};  S({mN}) = {Scum[mN]},  H1 = {H1(mN):.0f} (verhouding {Scum[mN]/H1(mN):.3f}),  H2 = {H2(mN):.0f} (verhouding {Scum[mN]/H2(mN):.3f})')
print(f'max |psi(x)-x| = {max(abs(psi[n]-n) for n in range(2,mN+1)):.1f};  max |S(x)-H2(x)| = {max(abs(Scum[n]-H2(n)) for n in range(9,mN+1)):.1f}')
ZWART = C.ZWART; ORANJE = C.KLEUR[5]; BLAUW = C.KLEUR[13]; GROEN = C.KLEUR[11]; GRIJS = (160, 160, 160)
def teken(img, box, uit):
    xa, xb, ya, yb = box
    A = Paneel(img, 0, 0, 900, 600 if uit else 900, xa, xb, ya, yb)
    A.xas(4000 if uit else 50); A.yas(4000 if uit else 50)
    n0 = max(int(xa), 1); ns = list(range(n0, int(xb) + 1))
    xx = [max(xa, 9) + (xb - max(xa, 9)) * i / 600 for i in range(601)]
    A.kromme(xx, xx, GRIJS, 2); A.kromme(xx, [H1(x) for x in xx], ORANJE, 2); A.kromme(xx, [H2(x) for x in xx], GROEN, 2)
    A.trap(ns, [psi[n] for n in ns], ZWART, 1 if uit else 2); A.trap(ns, [Scum[n] for n in ns], BLAUW, 1 if uit else 2)
    A.rand()
    if uit:
        B = Paneel(img, 0, 600, 900, 900, xa, xb, -110, 80); B.xas(4000); B.yas(20); B.lijn(xa, 0, xb, 0, GRIJS)
        B.trap(ns, [psi[n] - n for n in ns], ZWART)
        B.trap(ns, [Scum[n] - H2(n) if n >= 9 else 0 for n in ns], BLAUW); B.rand()
    return A
box_uit = (0, mN, 0, mN); box_in = (0, 400, 0, 400)
img = C.Img(900, 900); A = teken(img, box_uit, True); A.kader(*box_in); img.save(C.OUT + '3103_trappen_uit.png')
img = C.Img(900, 900); teken(img, box_in, False); img.save(C.OUT + '3103_trappen_in.png')
print('tijd', round(time.time() - t0, 1), 's')
