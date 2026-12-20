"""32-29 Robin's ongelijkheid: sigma(n)/(n ln ln n) tegen n (log), met de lijn e^gamma = 1.78107. Robin (1984)
bewees: onder de Riemann-hypothese geldt sigma(n) < e^gamma n ln ln n voor alle n > 5040; onvoorwaardelijk faalt
de ongelijkheid voor precies 26 getallen n >= 3 (kolossaal abundante getallen), het laatste 5040. In = n <= 5040 met
de 26 uitzonderingen gelabeld. Puzzel P50 (praime), Robin 1984. Zuivere Python."""
import math, time, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
N = 1_000_000
EG = math.exp(0.5772156649015329)                            # e^gamma
sigma = [0] * (N + 1)                                        # som-van-delers-zeef
for i in range(1, N + 1):
    for j in range(i, N + 1, i): sigma[j] += i
print(f'sigma-zeef tot {N}  ({time.time()-t0:.1f} s)')
def f(n): return sigma[n] / (n * math.log(math.log(n)))      # n >= 3
# uitzonderingen: f(n) >= e^gamma
EXC = [n for n in range(3, N + 1) if f(n) >= EG]
print(f'aantal n in [3,{N}] met sigma(n) >= e^gamma n ln ln n: {len(EXC)}')
print(f'de uitzonderingen: {EXC}')
print(f'grootste uitzondering: {max(EXC)} (verwacht 5040); alle <= 5040: {max(EXC) <= 5040}')
# bovenrand van de wolk per log-bin (de abundante kampioenen die naar e^gamma zakken)
NB = 90; lo, hi = math.log10(3), math.log10(N); bmax = [(-1.0, 0)] * NB
for n in range(3, N + 1):
    b = min(int((math.log10(n) - lo) / (hi - lo) * NB), NB - 1); v = f(n)
    if v > bmax[b][0]: bmax[b] = (v, n)
REC = [(n, v) for v, n in bmax if n]                         # (n, f) van de kampioen per bin
print(f'bovenrand: {len(REC)} kampioenen; eerste n met kampioen-f < e^gamma: '
      f'{next((n for n, v in REC if v < EG), None)}; laatste kampioenen n = {[n for n,_ in REC[-4:]]}')
ROOD = (200, 40, 40); GRIJS = (175, 175, 182); ORANJE = C.KLEUR[5]; BLAUW = C.KLEUR[13]
def teken_uit(img):
    A = Paneel(img, 0, 0, 900, 900, math.log10(3), math.log10(N), 0.6, 2.2); A.xas(1); A.yas(0.2)
    A.lijn(math.log10(3), EG, math.log10(N), EG, ROOD, 2)    # e^gamma
    step = max(1, N // 60000)                                # subsample voor de puntenwolk
    for n in range(3, N + 1, step): A.stip(math.log10(n), f(n), 0.8, GRIJS)
    xs = [math.log10(n) for n, _ in REC]; ys = [v for _, v in REC]
    A.trap(xs, ys, ORANJE, 2)                                # omhullende (records)
    for n in EXC: A.stip(math.log10(n), f(n), 2.5, ROOD)
    A.tekst(math.log10(3) + 0.05, EG + 0.03, '178', ROOD, 2)  # e^gamma ~ 1.78
    A.rand(); A.kader(math.log10(3), math.log10(5040), 1.68, 2.2); return A
def teken_in(img):                                           # n <= 5040: alle 26 uitzonderingen gelabeld (top geplafonneerd)
    TOP = 2.30; A = Paneel(img, 0, 0, 900, 900, math.log10(3), math.log10(5040), 1.74, TOP + 0.03); A.xas(0.5); A.yas(0.05)
    A.lijn(math.log10(3), EG, math.log10(5040), EG, ROOD, 2)
    A.lijn(math.log10(3), TOP, math.log10(5040), TOP, (210, 210, 210), 1)  # plafond: punten hierboven zijn geklemd
    for n in range(3, 5041):
        v = f(n)
        if v < EG: A.stip(math.log10(n), min(v, TOP), 1.0, GRIJS)
    for i, n in enumerate(EXC):
        v = f(n); yc = min(v, TOP); A.stip(math.log10(n), yc, 3.0, ROOD)   # op het plafond = f(n) nog hoger
        A.tekst(math.log10(n) - 0.02, yc + (0.015 if (i % 2 == 0 and v <= TOP) else -0.03), str(n), C.ZWART, 2)
    A.tekst(math.log10(3) + 0.02, EG - 0.028, '178', ROOD, 2)
    A.rand(); return A
img = C.Img(900, 900); teken_uit(img); img.save(C.OUT + '3229_robin_uit.png')
img = C.Img(900, 900); teken_in(img); img.save(C.OUT + '3229_robin_in.png')
print('tijd', round(time.time() - t0, 1), 's')
