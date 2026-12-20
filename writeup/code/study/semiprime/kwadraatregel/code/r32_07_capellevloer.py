"""32-07 Capelle-vloer: voor drie opeenvolgende priemen r<q<p geldt floor(pq/r)=p+q-r precies als (p-r)(q-r)<r.
uit: (p-r)(q-r)/r tegen r (beide log) als puntenwolk onder de lijn 1; de 15 uitzonderingen (ratio>=1) als grote rode
stippen, laatste bij r=1327; kleur van de wolk naar g1=q-r mod 6 (rood 0, blauw 2, oranje 4). in: zoom op kleine r
met de rode uitzonderingen gelabeld en de bovenomhullende die onder 1 duikt.
Theorie: eigen (praime FACTS 3017/conj-53: bewezen voor alle r>1327 bij p<=4e18 uit (p-r)^2<r en maximaal gat 1476).
Meting: tel de uitzonderingen tot 10^7 en de grootste rest-ratio erboven. Zuivere Python."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
from r14_common import priemen
t0 = time.time()
N = 10**7
P = priemen(N)
pts = []        # (r, ratio, g1 mod 6)
fails = []      # (r, ratio, q, p)
for i in range(len(P) - 2):
    r, q, p = P[i], P[i + 1], P[i + 2]
    val = (p - r) * (q - r) / r
    pts.append((r, val, (q - r) % 6))
    if val >= 1: fails.append((r, val, q, p))
rest = max((v, r) for r, v, _ in pts if r > 1327)
env = {}        # bovenomhullende per 0,1-decade van r
for r, v, _ in pts:
    b = int(math.log10(r) * 10); env[b] = max(env.get(b, 0), v)
rec = sorted((b / 10 + 0.05, v) for b, v in env.items())
print(f'priemen tot {N}: {len(P)}; uitzonderingen (ratio>=1): {len(fails)}')
print('r-waarden:', [r for r, *_ in fails])
print(f'grootste rest-ratio voor r>1327: {rest[0]:.4f} bij r={rest[1]}')

KL = {0: C.KLEUR[3], 2: C.KLEUR[13], 4: C.KLEUR[5]}
ROOD = (200, 40, 40)

def uit():
    img = C.Img(900, 900)
    A = Paneel(img, 60, 20, 890, 880, 0.0, 7.05, -5.5, 0.9)
    A.xas(1); A.yas(1)
    A.lijn(0, 0, 7.05, 0, C.ZWART, 2)                 # ratio = 1
    for r, v, k in pts:
        A.stip(math.log10(r), math.log10(v), 0.5, KL.get(k, C.GRIJS))
    A.kromme([x for x, v in rec], [math.log10(v) for x, v in rec], C.ZWART, 2)  # bovenomhullende
    for r, v, q, p in fails:
        A.stip(math.log10(r), math.log10(v), 6, ROOD)
    return img, A

def inn():
    img = C.Img(900, 900)
    B = Paneel(img, 60, 20, 890, 880, 0.2, 3.4, -2.6, 0.9)
    B.xas(1); B.yas(1)
    B.lijn(0.2, 0, 3.4, 0, C.ZWART, 2)
    for r, v, k in pts:
        if 0.2 <= math.log10(r) <= 3.4 and v > 10**-2.6:
            B.stip(math.log10(r), math.log10(v), 1.0, KL.get(k, C.GRIJS))
    B.kromme([x for x, v in rec if 0.2 <= x <= 3.4], [math.log10(v) for x, v in rec if 0.2 <= x <= 3.4], C.ZWART, 2)
    for r, v, q, p in fails:
        if math.log10(r) <= 3.4:
            B.stip(math.log10(r), math.log10(v), 7, ROOD)
            B.tekst(math.log10(r) - 0.03, math.log10(v) + 0.12, str(r), C.ZWART, 2)
    return img, B

img, A = uit()
A.kader(0.2, 3.4, -2.6, 0.9)
img.save(C.OUT + '3207_capellevloer_uit.png')
img, B = inn(); img.save(C.OUT + '3207_capellevloer_in.png')
print('tijd', round(time.time() - t0, 1), 's')
