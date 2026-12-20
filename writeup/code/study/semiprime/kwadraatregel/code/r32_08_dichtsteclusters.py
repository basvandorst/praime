"""32-08 dichtste clusters: trap k -> toelaatbare minimale breedte s(k) (A008407) tegen trap k -> kleinste gevonden
span van k opeenvolgende priemen (kleinste priem > k, zodat de pakkende kop 2,3,5,7 uitvalt), tot 10^7. De twee trappen
lopen samen tot k=10 en wijken daarna uiteen (gevonden > toelaatbaar) behalve waar de perfecte cluster al bestaat.
in: getallenlijn 0..120 met de twee kleinst mogelijke stroken: 17..73 (15 priemen, breedte 56) en 37..113 (19, breedte 76).
Theorie: Hardy-Littlewood toelaatbaarheid, s(k) = minimale diameter van een toelaatbare k-tupel (A008407, Engelsma);
repo FACTS 4002/4003. Meting: gevonden spans tot 10^7 vs s(k) en waar ze uiteenlopen. Zuivere Python."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
from r14_common import priemen
t0 = time.time()
P = priemen(10**7)
ADM = {2: 2, 3: 6, 4: 8, 5: 12, 6: 16, 7: 20, 8: 26, 9: 30, 10: 32, 11: 36, 12: 42,
       13: 48, 14: 50, 15: 56, 16: 60, 17: 66, 18: 70, 19: 76, 20: 80}
KMAX = 20
found = {}; cluster = {}
for k in range(2, KMAX + 1):
    best = 10**9; bw = None
    for i in range(len(P) - k + 1):
        if P[i] <= k: continue
        s = P[i + k - 1] - P[i]
        if s < best: best = s; bw = (P[i], P[i + k - 1])
    found[k] = best; cluster[k] = bw
div = next(k for k in range(2, KMAX + 1) if found[k] != ADM[k])
print(f'toelaatbaar vs gevonden (tot 10^7):')
for k in range(2, KMAX + 1):
    g = '=' if found[k] == ADM[k] else '>'
    print(f'  k={k:2d} adm={ADM[k]:3d} gevonden={found[k]:3d} {g} cluster {cluster[k][0]}..{cluster[k][1]}')
print(f'eerste uiteenloop bij k={div}; k=15 -> {cluster[15]}, k=19 -> {cluster[19]}')

BLAUW = C.KLEUR[13]; ROOD = C.KLEUR[3]

def uit():
    img = C.Img(900, 900)
    A = Paneel(img, 60, 20, 890, 880, 1.5, KMAX + 0.5, 0, 88)
    A.xas(1, label=True); A.yas(10)
    ks = list(range(2, KMAX + 1))
    A.trap(ks + [KMAX + 0.5], [ADM[k] for k in ks] + [ADM[KMAX]], BLAUW, 2)
    A.trap(ks + [KMAX + 0.5], [found[k] for k in ks] + [found[KMAX]], ROOD, 2)
    for k in ks:
        A.stip(k, ADM[k], 3, BLAUW); A.stip(k, found[k], 3, ROOD)
    # markeer de perfecte clusters k=15 (56) en k=19 (76)
    for k in (15, 19):
        A.lijn(k, 0, k, found[k], (170, 170, 170), 1)
        A.tekst(k - 0.3, found[k] + 2, str(found[k]), C.ZWART, 2)
    # uiteenloop bij k=div
    A.lijn(div, 0, div, 88, (200, 40, 40), 1)
    return img, A

def inn():
    img = C.Img(900, 900)
    # twee getallenlijnen 0..120
    B = Paneel(img, 40, 40, 890, 880, 0, 120, 0, 10)
    B.xas(10, label=True)
    kleine = [p for p in P if p <= 120]
    for (y0, a, b, lab, cl) in [(7.0, 17, 73, '15 priemen, breedte 56', BLAUW), (3.0, 37, 113, '19 priemen, breedte 76', ROOD)]:
        B.lijn(0, y0, 120, y0, (120, 120, 120), 1)
        # band
        B.vak(a, y0 + 0.25, b - a, 1.4, tuple(int(255 - 0.18 * (255 - c)) for c in cl))
        for p in kleine:
            c = cl if a <= p <= b else (170, 170, 170)
            B.lijn(p, y0 - 0.5, p, y0 + 0.5 if not (a <= p <= b) else y0 + 1.9, c, 2)
            B.tekst(p - 2, y0 - 1.4, str(p), C.ZWART, 1)
        B.stip(a, y0 + 2.4, 5, cl); B.stip(b, y0 + 2.4, 5, cl)
        B.tekst(a - 1, y0 + 2.9, str(a), cl, 2); B.tekst(b - 3, y0 + 2.9, str(b), cl, 2)
    return img, B

img, A = uit()
img.save(C.OUT + '3208_dichtsteclusters_uit.png')
img, B = inn(); img.save(C.OUT + '3208_dichtsteclusters_in.png')
print('tijd', round(time.time() - t0, 1), 's')
