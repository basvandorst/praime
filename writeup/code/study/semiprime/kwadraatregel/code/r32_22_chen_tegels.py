"""32-22 Chen-tegels: priemen p op volgorde als tegels; per rij k = 1..10 de klasse van p + 2k: priem (donker),
semipriem (midden) of geen van beide (licht). Uit: tien dichtheidsbanden (bakjes van 100 priemen tot 10^6);
in: de eerste 120 priemen als echte tegels, niet-Chen-priemen (k = 1) gelabeld. Chen 1973. Zuivere Python."""
import math, time, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
N = 10 ** 6; K = 10
def zeef(M):
    s = bytearray([1]) * (M + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(M) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, M + 1, i)))
    return s
M = N + 2 * K; Z = zeef(M); P = [i for i in range(2, N + 1) if Z[i]]
SEMI = bytearray(M + 1)                                          # semipriemen (ook kwadraten p^2)
for p in P:
    if p * p > M: break
    for q in P[P.index(p):]:
        if p * q > M: break
        SEMI[p * q] = 1
def klasse(n): return 0 if Z[n] else (1 if SEMI[n] else 2)        # 0 priem, 1 semipriem, 2 geen
KL = [[klasse(p + 2 * k) for p in P] for k in range(1, K + 1)]
print(f'{len(P)} priemen tot {N}; zeef + klassen {time.time() - t0:.1f} s')
# meting
chen = [p for p, c in zip(P, KL[0]) if c < 2]; niet = [p for p, c in zip(P, KL[0]) if c == 2]
print('Chen-priemen begin:', chen[:14]); print('eerste niet-Chen:', niet[:8])
def aandelen(ks, a, b):
    seg = ks[a:b]; n = len(seg); return tuple(round(seg.count(c) / n, 4) for c in (0, 1, 2))
for k in (1, 2, 3, 5, 10):
    print(f'k = {k:2d}: aandelen (priem, semi, geen) eerste 10^4 priemen {aandelen(KL[k-1], 0, 10000)}, laatste 10^4 {aandelen(KL[k-1], len(P) - 10000, len(P))}, alle {aandelen(KL[k-1], 0, len(P))}')
# Chen-aandeel en de verhouding semipriem/tweeling (heuristisch ~ ln ln x: semipriemen p+2 = qr zijn talrijker naarmate x groeit)
tw = KL[0].count(0); se = KL[0].count(1); print(f'k=1 tot 10^6: p+2 priem {tw}, p+2 semipriem {se}, geen {len(P) - tw - se}; Chen-aandeel {(tw + se) / len(P):.4f}; semi/tweeling = {se / tw:.3f}')
# twee priemen p+2k priem: Hardy-Littlewood-gewicht  prod_{q|k, q>2} (q-1)/(q-2) verklaart de verschillen tussen de rijen
def hl(k):
    w = 1.0; m = k
    for q in (3, 5, 7):
        if m % q == 0: w *= (q - 1) / (q - 2)
    return w
print('verhouding tweelingaandeel rij k / rij 1 tegen HL-gewicht:', [(k, round(KL[k-1].count(0) / tw, 3), round(hl(k), 3)) for k in range(1, K + 1)])
DONKER = (25, 50, 100); MIDDEN = (80, 150, 210); LICHT = (222, 232, 240); ROOD = (200, 40, 40)
def teken_uit(img):
    BAK = 100; VEN = 1000; nb = len(P) // BAK; hoog = 900 // K    # glijdend venster van 1000 priemen, stap 100
    for k in range(K):
        A = Paneel(img, 0, k * hoog, 900, (k + 1) * hoog, 0, nb, 0, 1)
        ks = KL[k]
        for b in range(nb):
            a0 = max(0, b * BAK + BAK // 2 - VEN // 2); seg = ks[a0:a0 + VEN]; n = len(seg)
            f0 = seg.count(0) / n; f1 = seg.count(1) / n
            A.vak(b, 0, 1, f0, DONKER); A.vak(b, f0, 1, f1, MIDDEN); A.vak(b, f0 + f1, 1, 1 - f0 - f1, LICHT)
        A.rand(); A.tekstpx(4, 4, str(k + 1), C.WIT, 2)
        if k == 0: A.kader(0, 6, 0, 1)                             # venster van 'in' = eerste 120 priemen (smaller dan 1 bak; kader verbreed)
    return
def teken_in(img):
    n = 120; hoog = 900 // K
    for k in range(K):
        A = Paneel(img, 0, k * hoog, 900, (k + 1) * hoog, 0, n, 0, 1)
        for i in range(n):
            c = KL[k][i]; A.vak(i, 0, 1, 1, (DONKER, MIDDEN, LICHT)[c])
            img.rect(int(A.px(i, 0)[0]), k * hoog, int(A.px(i, 0)[0]) + 1, (k + 1) * hoog, C.WIT)
        A.rand(); A.tekstpx(4, 4, str(k + 1), C.WIT if k < 1 else C.ZWART, 2)
        if k == 0:                                                 # label de niet-Chen-priemen (p + 2 geen van beide)
            j = 0
            for i in range(n):
                if KL[0][i] == 2:
                    A.tekst(i + 0.15, 0.55 - 0.18 * (j % 3), str(P[i]), C.ZWART, 1); j += 1
img = C.Img(900, 900); teken_uit(img); img.save(C.OUT + '3222_chen_tegels_uit.png')
img = C.Img(900, 900); teken_in(img); img.save(C.OUT + '3222_chen_tegels_in.png')
print('tijd', round(time.time() - t0, 1), 's')
