"""32-05 getekende Gilbreath-piramide: rij k = D_k (verschilrij zónder absolute waarde) van de eerste 900 priemen,
kleur = teken (blauw +, rood -), helderheid = log2|D| ten opzichte van 2^(k-1) p; eronder de linkerrand van de
absolute piramide (Gilbreath 1958: allemaal 1). In: n <= 36, k <= 14 met getallen en bogen tussen gelijke termen
in één rij (repo FACTS 9826, eigen bewijs: elke D_k heeft oneindig veel gelijke paren; D_9 heeft 220 op n = 2 en 14).
Meting: Gilbreath voor 3000 rijen; eerste herhaling per rij k <= 24; grens som|D_k| < 2^(k-1) p_(N+k). Zuivere Python."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r14_common import priemen
t0 = time.time()
P = priemen(40000)
# Gilbreath met absolute waarden: linkerrand van 3000 rijen (rij k gebruikt p_1..p_(k+1))
M = 3000; rij = P[:M + 1]; rand = []
for k in range(1, M + 1):
    rij = [abs(rij[i + 1] - rij[i]) for i in range(len(rij) - 1)]; rand.append(rij[0])
print(f'Gilbreath: linkerrand van rij 1..{M} is 1? {all(r == 1 for r in rand)}; eerste rij waarin term 2 ook < 3 blijft ...')
# getekende verschillen D_k voor N termen
N = 900; D = [P[:N]]
for k in range(1, N - 1): D.append([D[-1][i + 1] - D[-1][i] for i in range(len(D[-1]) - 1)])
herh = {}
for k in range(1, 25):
    gezien = {}; eerste = None
    for i, v in enumerate(D[k]):
        if v in gezien: eerste = (v, gezien[v] + 1, i + 1); break
        gezien[v] = i
    herh[k] = eerste
print('eerste gelijke paar per rij k (waarde, n1, n2):', {k: herh[k] for k in (1, 2, 3, 5, 9, 12, 16, 20, 24)})
chk = D[9][1] == D[9][13] == 220
print(f'D_9: n=2 -> {D[9][1]}, n=14 -> {D[9][13]} (repo: 220): {chk}')
for k in (5, 10, 20, 40):
    Nk = 500; s = sum(abs(v) for v in D[k][:Nk]); grens = 2 ** (k - 1) * P[Nk + k - 1]
    print(f'  k={k}: som|D_k| over {Nk} termen = {s:.3e}, grens 2^(k-1) p_(N+k) = {grens:.3e}, verhouding {s / grens:.4f}')
BLAUW = C.KLEUR[13]; ROOD = C.KLEUR[3]
def kleur(v, k):
    if v == 0: return (235, 235, 230)
    f = min(1.0, (math.log2(abs(v)) + 1) / (k + 3))             # 2^(k-1)*klein ~ rijmaat
    f = 0.25 + 0.75 * f
    base = BLAUW if v > 0 else ROOD
    return tuple(int(255 - f * (255 - c)) for c in base)
K = 450
img = C.Img(900, 900)
for k in range(K):
    for i, v in enumerate(D[k]):
        img.rect(i, 2 * k, i + 1, 2 * k + 2, kleur(v, k))
# linkerrand van de absolute piramide als dunne gele streep (1 = geel), zou één kleur moeten zijn
for k in range(1, K): img.rect(0, 2 * k, 3, 2 * k + 2, (250, 200, 60) if rand[k - 1] == 1 else (0, 0, 0))
img.rect(0, 0, 37, 1, (200, 40, 40)); img.rect(0, 30, 37, 31, (200, 40, 40)); img.rect(36, 0, 37, 31, (200, 40, 40))
img.save(C.OUT + '3205_gilbreath_uit.png')
# in: n <= 36, k <= 14, cellen 25 x 60 px, getallen, bogen tussen gelijke termen per rij
img = C.Img(900, 900); cw, ch = 25, 60
for k in range(15):
    for i in range(36 - k):
        v = D[k][i]; img.rect(i * cw, k * ch + 18, (i + 1) * cw - 1, (k + 1) * ch - 1, kleur(v, k))
        t = str(v); img.text(i * cw + 2, k * ch + 40, t[:6], C.ZWART if abs(v) < 10 ** 6 else (120, 120, 120), 1)
    gezien = {}
    for i in range(36 - k):
        v = D[k][i]
        if v in gezien:
            for j in gezien[v]:
                xa, xb = j * cw + cw // 2, i * cw + cw // 2; r = (xb - xa) / 2; cx = (xa + xb) / 2; y0 = k * ch + 16
                for s in range(int(r * 3.2) + 1):
                    a = math.pi * s / (r * 3.2); img.put(int(cx - r * math.cos(a)), int(y0 - min(14, r * 0.5) * math.sin(a)), C.ZWART)
            gezien[v].append(i)
        else: gezien[v] = [i]
img.save(C.OUT + '3205_gilbreath_in.png')
print('tijd', round(time.time() - t0, 1), 's')
