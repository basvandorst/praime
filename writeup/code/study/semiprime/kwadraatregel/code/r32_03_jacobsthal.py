"""32-03 Jacobsthal-ringen: Z/p# voor p = 5, 7, 11, 13 als ring, coprieme resten als lichtpunten, langste donkere boog
(j(p#) - 1 opeenvolgende niet-coprieme resten) rood. Jacobsthal 1960: j(30)=6, j(210)=10, j(2310)=14, j(30030)=22.
In: Z/30030 uitgerold in 143 rijen van 210 met alle donkere bogen van maximale lengte rood.
Meting: j(p#) tot 19# en aantal/ligging van de maximale bogen. Zuivere Python."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
PR = [2, 3, 5, 7, 11, 13, 17, 19]
def coprime_mask(n, ps):
    m = bytearray([1]) * n
    for p in ps: m[0::p] = bytearray(len(range(0, n, p)))
    return m
def runs(m):
    """Langste run van nullen (cyclisch) en alle startposities van runs met die lengte."""
    n = len(m); best = 0; starts = []; i = 0
    # m[0] = 0 altijd (0 deelt alles); cyclisch: begin bij een 1
    s = m.index(1)
    i = s; L = 0; st = None
    for k in range(n + 1):
        j = (s + k) % n
        if m[j] == 0:
            if L == 0: st = j
            L += 1
        else:
            if L > best: best = L; starts = [st]
            elif L == best and L > 0: starts.append(st)
            L = 0
    return best, starts
J = {}; INFO = {}
n = 1
for p in PR:
    n *= p; ps = [q for q in PR if q <= p]
    m = coprime_mask(n, ps); L, st = runs(m)
    J[p] = L + 1; INFO[p] = (n, m, L, st)
    print(f'{p}# = {n}: j = {L + 1} (langste donkere boog {L}), {len(st)} bogen van die lengte, starts {st[:6]}{"..." if len(st) > 6 else ""}')
bekend = {2: 2, 3: 4, 5: 6, 7: 10, 11: 14, 13: 22, 17: 26, 19: 34}
print('afwijking van Jacobsthal/FACTS 3022:', {p: (J[p], bekend[p]) for p in PR if J[p] != bekend[p]} or 'geen')
# vergelijk met het maximale priemgat dat voor het eerst na p#-schaal... eenvoudiger: j(p#)-1 tegen het grootste gat onder p#
from r14_common import priemen
Pr = priemen(30030)
mg = {}
for p in (5, 7, 11, 13):
    n = INFO[p][0]; q = [x for x in Pr if x <= n]; mg[p] = max(q[i + 1] - q[i] for i in range(len(q) - 1))
print('grootste priemgat onder p# tegen j(p#)-1:', {p: (mg[p], J[p] - 1) for p in (5, 7, 11, 13)})
LICHT = (250, 200, 60); DONKER = (30, 30, 50); ROOD = (220, 50, 40)
def ring(img, cx, cy, R, p, w):
    """Ring met per pixel-boog de helderheid = aandeel coprieme resten in dat boogje (bij n > omtrek gemiddeld)."""
    n, m, L, st = INFO[p]
    img.ring(cx, cy, R + w / 2 + 1, w + 2, DONKER)
    bins = int(2 * math.pi * R * 1.5)
    for b in range(bins):
        i0 = b * n // bins; i1 = max((b + 1) * n // bins, i0 + 1)
        f = sum(m[i0:i1]) / (i1 - i0)
        if f == 0: continue
        c = tuple(int(DONKER[k] + f * (LICHT[k] - DONKER[k])) for k in range(3))
        a = 2 * math.pi * (b + 0.5) / bins - math.pi / 2
        for t in range(w):
            r = R - w / 2 + t
            img.put(int(cx + r * math.cos(a)), int(cy + r * math.sin(a)), c)
    for s in st:                                       # maximale donkere bogen: rode boog net buiten de ring
        for k in range(L * 40 + 1):
            a = 2 * math.pi * (s + k / 40) / n - math.pi / 2
            for t in range(6):
                r = R + w / 2 + 6 + t
                img.put(int(cx + r * math.cos(a)), int(cy + r * math.sin(a)), ROOD)
    img.text(cx - 40, cy - 30, str(n), C.ZWART, 3); img.text(cx - 14, cy + 10, str(L), ROOD, 4)
img = C.Img(900, 900)
for (p, cx, cy) in [(5, 225, 225), (7, 675, 225), (11, 225, 675), (13, 675, 675)]:
    ring(img, cx, cy, 180, p, 22)
# kader om de ring 30030
img.rect(455, 455, 895, 457, (200, 40, 40)); img.rect(455, 893, 895, 895, (200, 40, 40)); img.rect(455, 455, 457, 895, (200, 40, 40)); img.rect(893, 455, 895, 895, (200, 40, 40))
img.save(C.OUT + '3203_jacobsthal_uit.png')
# in: 30030 uitgerold, 143 rijen van 210; cel 4x6 px -> 840 x 858
img = C.Img(900, 900, DONKER)
n, m, L, st = INFO[13]
X0, Y0, cw, ch = 30, 20, 4, 6
for i in range(n):
    if m[i]: r, c = divmod(i, 210); img.rect(X0 + c * cw, Y0 + r * ch, X0 + (c + 1) * cw, Y0 + (r + 1) * ch, LICHT)
for s in st:
    for k in range(L):
        i = (s + k) % n; r, c = divmod(i, 210); img.rect(X0 + c * cw, Y0 + r * ch, X0 + (c + 1) * cw, Y0 + (r + 1) * ch, ROOD)
img.text(X0 + 2, Y0 + 143 * ch + 4, '210', LICHT, 2); img.text(X0 + 2 + 210 * cw - 60, Y0 + 143 * ch + 4, '30030', LICHT, 2)
img.save(C.OUT + '3203_jacobsthal_in.png')
print('tijd', round(time.time() - t0, 1), 's')
