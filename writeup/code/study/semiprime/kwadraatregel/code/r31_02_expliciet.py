"""31-02 golven van de expliciete formule: psi(x) - x opgebouwd uit de eerste K nulpunten (von Mangoldt 1895),
tegen de echte Chebyshev-trap; priemen (Λ = ln p), priemmachten (Λ = ln p) en lijstgetallen pq (Λ = 0) als tikjes."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C, r31_zeta as Zt
from r31_paneel import Paneel
t0 = time.time()
G = Zt.nulpunten(240.0)                                    # 102 nulpunten gamma_k
XMAX = 300
Lam = [0.0] * (XMAX + 1)
for n in range(2, XMAX + 1):
    p = C.spf[n]; m = n
    while m % p == 0: m //= p
    if m == 1: Lam[n] = math.log(p)
psi = [0.0] * (XMAX + 1)
for n in range(1, XMAX + 1): psi[n] = psi[n - 1] + Lam[n]
def psi_K(x, K):
    """Expliciete formule: x - sum_rho x^rho/rho - ln 2pi - 1/2 ln(1 - x^-2), met de eerste K nulpuntparen."""
    L = math.log(x); sx = math.sqrt(x); s = 0.0
    for g in G[:K]: s += (0.5 * math.cos(g * L) + g * math.sin(g * L)) / (0.25 + g * g)
    return x - 2 * sx * s - math.log(2 * math.pi) - 0.5 * math.log(1 - x ** -2)
def psi_echt(x):
    n = int(x); return psi[n] if x > n else psi[n] - 0.5 * Lam[n]       # middelwaarde in een sprong
# meting: wortel-gemiddelde-kwadraatfout op een fijn rooster (buiten de sprongen) voor K = 10 en K = 102
xs = [2.0 + (XMAX - 2) * i / 6000 for i in range(6001)]
def rms(K): return math.sqrt(sum((psi_K(x, K) - psi_echt(x)) ** 2 for x in xs) / len(xs))
r10, rK = rms(10), rms(len(G))
lijst = [r[2] for r in C.S if r[2] <= XMAX]; priem = [p for p in C.PR if p <= XMAX]
fout_pq = sum(abs(psi_K(m, len(G)) - psi[m]) for m in lijst) / len(lijst)
fout_p = sum(abs(psi_K(p, len(G)) - psi_echt(p)) for p in priem) / len(priem)
print(f'rms(psi_K - psi) op [2,{XMAX}]: K=10: {r10:.3f}  K={len(G)}: {rK:.3f}')
print(f'gem. |fout| bij {len(lijst)} lijstgetallen (Λ=0): {fout_pq:.3f}; bij {len(priem)} priemen (midden sprong): {fout_p:.3f}')
ZWART = C.ZWART; LICHTBLAUW = (150, 190, 230); BLAUW = C.KLEUR[13]; GRIJS = (160, 160, 160)
def teken(img, box, r, uit):
    xa, xb, ya, yb = box
    A = Paneel(img, 0, 0, 900, 900, xa, xb, ya, yb)
    A.xas(50 if uit else 5); A.yas(2 if uit else 1)
    A.lijn(xa, 0, xb, 0, GRIJS)
    xx = [max(xa, 2.0) + (xb - max(xa, 2.0)) * i / 1500 for i in range(1501)]
    A.kromme(xx, [psi_K(x, 10) - x for x in xx], LICHTBLAUW, 2)
    A.kromme(xx, [psi_K(x, len(G)) - x for x in xx], BLAUW, 2)
    # echte trap psi(x) - x: schuine stukken (helling -1) tussen de sprongen
    for n in range(max(int(xa), 2), int(xb) + 1):
        A.lijn(n, psi[n] - n, n + 1, psi[n] - n - 1, ZWART, 2)
        if Lam[n] > 0: A.lijn(n, psi[n - 1] - n, n, psi[n] - n, ZWART, 2)
    # tikjes onderaan: priemen zwart, priemmachten grijs, lijstgetallen in kleur van p
    h = (yb - ya) * 0.03
    for n in range(max(int(xa), 2), int(xb) + 1):
        if n in C.PRS: A.lijn(n, ya, n, ya + h, ZWART, 2 if not uit else 1)
        elif Lam[n] > 0: A.lijn(n, ya, n, ya + h, GRIJS, 2 if not uit else 1)
        elif n in C.SEMD: A.lijn(n, ya, n, ya + 1.6 * h, C.kleur(C.SEMD[n][3]), 3 if not uit else 1)
    A.rand(); return A
box_uit = (2, XMAX, -14, 8); box_in = (60, 100, -8, 4)
img = C.Img(900, 900); A = teken(img, box_uit, 1, True); A.kader(*box_in); img.save(C.OUT + '3102_expliciet_uit.png')
img = C.Img(900, 900); teken(img, box_in, 1, False); img.save(C.OUT + '3102_expliciet_in.png')
print('tijd', round(time.time() - t0, 1), 's')
