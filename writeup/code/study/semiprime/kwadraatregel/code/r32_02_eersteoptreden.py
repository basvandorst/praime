"""32-02 eerste optreden van elk gat: g tegen ln(eerste priem voor het gat), kromme ln p = sqrt(g) (Shanks 1964),
band 0,12...30,83 * sqrt(g) * e^sqrt(g) (repo FACTS 10206), kleur g mod 6. Priemen tot 10^7.
Meting: welke gaten verschijnen vóór kleinere gaten (inversies), en klopt de tabel van FACTS 3019? Zuivere Python."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
from r14_common import priemen
t0 = time.time()
N = 10**7
P = priemen(N)
eerste = {}                                  # g -> priem vóór het eerste gat g
for i in range(len(P) - 1):
    g = P[i + 1] - P[i]
    if g not in eerste: eerste[g] = P[i]
G = sorted(eerste)
ontbr = [g for g in range(2, max(G), 2) if g not in eerste]
# inversies: g komt eerder dan een kleiner gat
inv = []
for g in G:
    kl = [h for h in G if h < g and eerste[h] > eerste[g]]
    if kl: inv.append((g, eerste[g], kl))
repo = {2: 3, 4: 7, 6: 23, 8: 89, 10: 139, 12: 199, 14: 113, 16: 1831, 18: 523, 20: 887, 22: 1129, 24: 1669, 26: 2477, 28: 2971,
        30: 4297, 32: 5591, 34: 1327, 36: 9551, 38: 30593, 40: 19333}
fout = {g: (eerste.get(g), v) for g, v in repo.items() if eerste.get(g) != v}
def onder(g): return math.log(0.12) + 0.5 * math.log(g) + math.sqrt(g)
def boven(g): return math.log(30.83) + 0.5 * math.log(g) + math.sqrt(g)
buiten = [g for g in G if g > 2 and not (onder(g) <= math.log(eerste[g]) <= boven(g))]
zes = [g for g in G if g % 6 == 0 and g > 2]; nzes = [g for g in G if g % 6 and g > 2]
res = lambda L: sum(math.log(eerste[g]) - math.sqrt(g) for g in L) / len(L)
print(f'gaten tot {N}: {len(G)} verschillende, grootste {max(G)} (na {eerste[max(G)]}); ontbrekende even gaten onder het maximum: {ontbr}')
print(f'inversies (g, p, kleinere gaten die later komen): {len(inv)}')
for g, p, kl in inv: print('  ', g, p, kl)
print('afwijking van FACTS 3019:', fout if fout else 'geen (20 van 20 gelijk)')
print(f'buiten de band 0,12...30,83: {buiten}; gemiddelde ln p - sqrt(g): 6|g {res(zes):+.3f} ({len(zes)}), anders {res(nzes):+.3f} ({len(nzes)})')
KL = {0: C.KLEUR[3], 2: C.KLEUR[13], 4: C.KLEUR[5]}
GRIJS = (150, 150, 150)
def teken(g0, g1, y0, y1, r, k, labels):
    img = C.Img(900, 900)
    A = Paneel(img, 0, 0, 900, 900, g0, g1, y0, y1)
    A.xas(2 if g1 <= 50 else 20); A.yas(1 if y1 <= 12 else 2)
    xs = [max(g0, 1) + (g1 - max(g0, 1)) * i / 400 for i in range(401)]
    A.kromme(xs, [math.sqrt(x) for x in xs], C.ZWART, 2)
    A.kromme(xs, [onder(x) for x in xs], GRIJS, 1); A.kromme(xs, [boven(x) for x in xs], GRIJS, 1)
    # records (maximale gaten) verbinden als trap in lichtgrijs: eerste optreden van een nieuw record
    for g in G:
        if g0 <= g <= g1:
            A.stip(g, math.log(eerste[g]), r, KL.get(g % 6, GRIJS))
            if labels: A.tekst(g - 0.6, math.log(eerste[g]) + 0.55, str(eerste[g]), C.ZWART, k)
    for g, p, kl in inv:                            # inversie: ring om het punt
        if g0 <= g <= g1:
            X, Y = A.px(g, math.log(p)); img.ring(X, Y, r + 4, 2, C.ZWART)
    A.rand()
    return img, A
img, A = teken(0, 158, 0, 17, 4, 2, False); A.kader(1, 41, 0.8, 11.2); img.save(C.OUT + '3202_eersteoptreden_uit.png')
img, B = teken(1, 41, 0.8, 11.2, 8, 2, True); img.save(C.OUT + '3202_eersteoptreden_in.png')
print('tijd', round(time.time() - t0, 1), 's')
