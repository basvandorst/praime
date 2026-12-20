"""32-01 gatenproduct: g_n·g_{n+1}/p_{n+1} tegen de middelste priem p_{n+1} (beide log), kleur g_n mod 6.
Repo-bewering (FACTS 9824, eigen bewijs): product < p_{n+1} voor alle n behalve n = 3 (5,7,11) en n = 8 (19,23,29).
Meting: tel de uitzonderingen tot 10^7 en het grootste quotiënt daarna; lopend record als trap. Zuivere Python."""
import math, time, sys, os
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
from r14_common import priemen
t0 = time.time()
N = 10**7
P = priemen(N)
G = [P[i + 1] - P[i] for i in range(len(P) - 1)]
# punten: (middelste priem, quotiënt, g_n mod 6)
pts = []
for n in range(len(G) - 1):
    q = G[n] * G[n + 1] / P[n + 1]
    pts.append((P[n + 1], q, G[n] % 6))
uitz = [(P[n], P[n + 1], P[n + 2], G[n] * G[n + 1]) for n in range(len(G) - 1) if G[n] * G[n + 1] >= P[n + 1]]
rest = max((q, p) for p, q, _ in pts if p > 29)
env = {}                                # bovenomhullende: grootste quotiënt per 0,1-decade van p
for p, q, _ in pts:
    b = int(math.log10(p) * 10); env[b] = max(env.get(b, 0), q)
rec = sorted((b / 10 + 0.05, q) for b, q in env.items())
# record van het product zelf: hoe groot wordt g_n g_{n+1} vergeleken met ln^4 p (Cramér-schaal)?
prodmax = max((G[n] * G[n + 1], P[n + 1]) for n in range(len(G) - 1))
print(f'priemen tot {N}: {len(P)}; uitzonderingen g_n g_(n+1) >= p_(n+1): {len(uitz)} -> {uitz}')
print(f'grootste quotiënt voor p > 29: {rest[0]:.4f} bij p = {rest[1]}; grootste product {prodmax[0]} bij p = {prodmax[1]} (ln^4 p = {math.log(prodmax[1])**4:.0f})')
print('bovenomhullende (log10 p, max q):', [(round(x, 2), round(q, 3)) for x, q in rec[::10]])
KL = {0: C.KLEUR[3], 2: C.KLEUR[13], 4: C.KLEUR[5]}      # g mod 6: 0 rood, 2 blauw, 4 oranje
GRIJS = (150, 150, 150)
def uit():
    img = C.Img(900, 900)
    A = Paneel(img, 0, 0, 900, 900, 0.0, 7.05, -5.2, 0.4)
    A.xas(1); A.yas(1)
    A.lijn(0, 0, 7.05, 0, C.ZWART, 2)
    for p, q, k in pts: A.stip(math.log10(p), math.log10(q), 0.5, KL.get(k, GRIJS))
    # lopend record als zwarte trap; uitzonderingen als grote rode stippen
    A.kromme([x for x, q in rec], [math.log10(q) for x, q in rec], C.ZWART, 2)
    for a, b, c, pr in uitz: A.stip(math.log10(b), math.log10(pr / b), 6, (200, 40, 40))
    # Cramér-schaal: ln^4 p / p als grijze kromme
    xs = [0.5 + 6.5 * i / 300 for i in range(301)]
    A.kromme(xs, [math.log10(math.log(10**x)**4 / 10**x) for x in xs], GRIJS, 1)
    A.tekstpx(10, 10, '1', C.ZWART, 3)
    return img, A
def inn():
    img = C.Img(900, 900)
    B = Paneel(img, 0, 0, 900, 900, 0, 125, 0, 1.3)
    B.xas(10); B.yas(0.2)
    B.lijn(0, 1, 125, 1, C.ZWART, 2)
    for p, q, k in pts:
        if p <= 125:
            B.stip(p, q, 7, KL.get(k, GRIJS)); B.tekst(p - 3, q + 0.09, str(p), C.ZWART, 2)
    for a, b, c, pr in uitz: B.stip(b, pr / b, 11, (200, 40, 40)); B.stip(b, pr / b, 6, KL.get((b - a) % 6, GRIJS))
    return img, B
img, A = uit(); A.kader(math.log10(2), math.log10(125), -5.2, 0.12); img.save(C.OUT + '3201_gatenproduct_uit.png')
img, B = inn(); img.save(C.OUT + '3201_gatenproduct_in.png')
print('tijd', round(time.time() - t0, 1), 's')
