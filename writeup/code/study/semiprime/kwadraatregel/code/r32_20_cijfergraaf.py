"""32-20 Cijferverander-graaf: knopen = k-cijferige priemen, kant = Hamming-afstand 1 in de decimale cijfers
(één positie verandert, zelfde lengte, geen voorloopnul). Graad = aantal priembuur; geïsoleerde knopen
(digitally delicate / weakly primes, graad 0) rood. Langste rij k-cijferige priemen (= langste pad) heeft
N − isolaten − max(0, graad1 − 2) knopen: 143 (k=3), 1061 (k=4). writeup/1132.md; A050249/A192545."""
import sys, time
sys.path.insert(0, 'code'); import r32_common as C
t0 = time.time()

def graaf(k):
    lo, hi = 10 ** (k - 1), 10 ** k
    Z = C.zeef(hi); primes = [p for p in range(lo, hi) if Z[p]]
    pset = set(primes); deg = {}
    for p in primes:
        d = 0; pw = 1
        for pos in range(k):
            cur = (p // pw) % 10
            for nd in range(10):
                if nd == cur: continue
                if pos == k - 1 and nd == 0: continue       # geen voorloopnul
                q = p + (nd - cur) * pw
                if q in pset: d += 1
            pw *= 10
        deg[p] = d
    return primes, deg

info = {}
for k in (3, 4):
    primes, deg = graaf(k)
    N = len(primes); iso = sum(1 for p in primes if deg[p] == 0); d1 = sum(1 for p in primes if deg[p] == 1)
    bound = N - iso - max(0, d1 - 2)
    info[k] = (primes, deg, N, iso, d1, bound)
    print(f'k={k}: N={N}, geïsoleerd={iso}, graad-1={d1}, max graad={max(deg.values())}, '
          f'gem graad={sum(deg.values())/N:.2f}, grens langste rij={bound}')
print('  verwacht (writeup 1132): k=3 → 143 (geen isolaten), k=4 → 1061')
# controle: eerste digitally delicate priem 294001 (k=6) is echt geïsoleerd
Z6 = C.zeef(10 ** 6); p0 = 294001; pw = 1; buren = 0
for pos in range(6):
    cur = (p0 // pw) % 10
    for nd in range(10):
        if nd != cur and not (pos == 5 and nd == 0):
            if Z6[p0 + (nd - cur) * pw]: buren += 1
    pw *= 10
print(f'controle k=6: 294001 heeft {buren} priembuur (digitally delicate ⇔ 0):', buren == 0)

# ---------- beeld ----------
from r31_paneel import Paneel
def kl(d, dmax):
    if d == 0: return (225, 45, 45)                         # geïsoleerd = rood
    f = min(1.0, d / dmax)
    return (int(230 - f * 200), int(235 - f * 120), int(120 + f * 110))
pr3, dg3, *_ = info[3]; pr4, dg4, *_ = info[4]
dmax = max(max(dg3.values()), max(dg4.values()))

# uit: alle k=3 én k=4 priemen op (p%100, p//100); y=1…9 is k=3, y=10…99 is k=4
img = C.Img(900, 900)
P = Paneel(img, 40, 20, 876, 876, 0, 100, 0, 100); P.rand()
for p in pr4: P.vak(p % 100, p // 100, 1, 1, kl(dg4[p], dmax))
for p in pr3: P.vak(p % 100, p // 100, 1, 1, kl(dg3[p], dmax))
P.kader(0, 100, 0, 10)                                       # k=3-band -> 'in'
for x in (0, 50, 99): img.text(int(P.px(x, 0)[0]), 880, str(x), C.ZWART, 2)
img.text(6, int(P.px(0, 50)[1]), '50', C.ZWART, 2)
img.save(C.OUT + '3220_cijfergraaf_uit.png')

# in: k=3-graaf (143 priemen) met kanten en graadkleur op (p%100, p//100), y=1…9
img = C.Img(900, 900)
P = Paneel(img, 40, 20, 876, 876, 0, 100, 1, 10); P.rand()
pset3 = set(pr3)
# kanten (Hamming-1) als lichte lijnen
for p in pr3:
    pw = 1
    for pos in range(3):
        cur = (p // pw) % 10
        for nd in range(cur + 1, 10):
            if pos == 2 and nd == 0: continue
            q = p + (nd - cur) * pw
            if q in pset3:
                P.lijn(p % 100 + 0.5, p // 100 + 0.5, q % 100 + 0.5, q // 100 + 0.5, (205, 205, 215))
        pw *= 10
for p in pr3:
    P.stip(p % 100 + 0.5, p // 100 + 0.5, 4.5, kl(dg3[p], dmax))
for x in (0, 25, 50, 75, 99): img.text(int(P.px(x, 1)[0]), 880, str(x), C.ZWART, 2)
for y in range(1, 10): img.text(14, int(P.px(0, y + 0.5)[1]) - 5, str(y), C.ZWART, 2)
img.save(C.OUT + '3220_cijfergraaf_in.png')
print('tijd', round(time.time() - t0, 1), 's')
