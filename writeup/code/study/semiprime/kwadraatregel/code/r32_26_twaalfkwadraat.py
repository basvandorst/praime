"""32-26 12m^2 - 11 is bijna altijd priem of semipriem: m op x, Omega(12m^2-11) als kleur (1 priem / 2 semipriem /
3+); tot ver zijn er vrijwel alleen twee kleuren. Tweede paneel: een priem q deelt 12m^2-11 voor een of andere m
precies dan als 33 een kwadraatrest is mod q, d.w.z. Jacobi (33/q) = 1 -> de 'nooit-delers' 2,3,5,7,13,19,23,...
zijn juist de niet-resten. Puzzel 596 (praime). Zuivere Python."""
import math, time, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
MMAX = 3000                                                   # m = 1..3000 -> v = 12m^2-11 tot ~1.08*10^8
VMAX = 12 * MMAX * MMAX
def zeef(M):
    s = bytearray([1]) * (M + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(M) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, M + 1, i)))
    return s
SQ = math.isqrt(VMAX) + 1; Zs = zeef(SQ)
SMALL = [i for i in range(2, SQ + 1) if Zs[i]]                # priemen tot sqrt(Vmax) ~ 10400 voor trial division
def Omega3(v):                                                # Omega(v), afgekapt op 3 (1 / 2 / 3+)
    k = 0
    for p in SMALL:
        if p * p > v: break
        while v % p == 0:
            v //= p; k += 1
            if k >= 3: return 3
    if v > 1: k += 1
    return min(k, 3)
OM = [0] * (MMAX + 1)
cnt = {0: 0, 1: 0, 2: 0, 3: 0}
for m in range(1, MMAX + 1):
    v = 12 * m * m - 11; o = Omega3(v); OM[m] = o; cnt[o] += 1
tot = MMAX
print(f'Omega(12m^2-11) voor m=1..{MMAX}: priem {cnt[1]} ({cnt[1]/tot:.1%}), semipriem {cnt[2]} ({cnt[2]/tot:.1%}), 3+ {cnt[3]} ({cnt[3]/tot:.1%})')
print(f'aandeel priem+semipriem = {(cnt[1]+cnt[2])/tot:.1%}  ({time.time()-t0:.1f} s)')
# controlemeting: welke priemen q delen ooit 12m^2-11, en de voorspelling via Jacobi (33/q)
def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
QS = [q for q in SMALL if q < 250]
deelt_echt = set(); mis = []
for q in QS:
    ok = any((12 * (m * m) - 11) % q == 0 for m in range(q))  # bestaat m met q | 12m^2-11 ?
    pred = jacobi(33, q) == 1                                  # (33/q) = 1
    if ok: deelt_echt.add(q)
    if ok != pred and q not in (2, 3, 11): mis.append(q)          # 3 en 11 delen 33 (Jacobi 0): bekende randgevallen
nooit = [q for q in QS if q not in deelt_echt]
print(f'priemen q < 250 die NOOIT 12m^2-11 delen: {nooit[:14]}{"..." if len(nooit)>14 else ""} ({len(nooit)} stuks)')
print(f'voorspelling (33/q)=1 klopt voor alle q behalve de delers van 33 (q=3,11); echte mismatches: {mis}')
ROOD = C.KLEUR[3]; BLAUW = C.KLEUR[13]; GROEN = (40, 150, 60); GRIJS = (165, 165, 175); ZWART = C.ZWART
KL = {0: GRIJS, 1: BLAUW, 2: (120, 170, 60), 3: ROOD}                   # priem / semipriem / 3+
def strip(A, xa, xb):                                          # kleurenband: per m een verticale kolom, kleur = Omega
    for m in range(max(1, int(xa)), min(MMAX, int(xb)) + 1): A.lijn(m, 0, m, 1, KL[OM[m]])
    A.rand()
def teken_uit(img):
    A = Paneel(img, 0, 0, 900, 300, 0, MMAX, 0, 1); A.xas(500, label=True); strip(A, 0, MMAX); A.kader(0, 120, 0, 1)
    # middenpaneel: Omega-dichtheid in glijdend venster (aandeel priem / semipriem / 3+ tegen m)
    W = 100; frac = {1: [], 2: [], 3: []}; xs = []
    for c in range(W, MMAX + 1, 20):
        seg = OM[c - W:c]; n = len(seg); xs.append(c)
        frac[1].append(sum(o == 1 for o in seg) / n); frac[2].append(sum(o == 2 for o in seg) / n); frac[3].append(sum(o >= 3 for o in seg) / n)
    M = Paneel(img, 0, 300, 900, 620, 0, MMAX, 0, 1); M.xas(500); M.yas(0.25)
    M.kromme(xs, frac[1], BLAUW, 2); M.kromme(xs, [a + b for a, b in zip(frac[1], frac[2])], GROEN, 2)
    M.kromme(xs, frac[3], ROOD, 2); M.rand()
    # onderpaneel: Jacobi (33/q) staafjes voor q < 250; groen (=1, deelt) / grijs (=-1, nooit); rood = echt deelt
    B = Paneel(img, 0, 620, 900, 900, 0, 250, -1.3, 1.3); B.xas(50); B.lijn(0, 0, 250, 0, ZWART, 1)
    for q in QS:
        j = jacobi(33, q); B.vak(q - 1.2, 0, 2.4, j if j else 0.001, GROEN if j == 1 else GRIJS)
        if q in deelt_echt: B.stip(q, 1.15, 2.0, ROOD)
    B.tekst(4, 1.25, '33'); B.rand(); return A
def teken_in(img):
    A = Paneel(img, 0, 0, 900, 700, 0, 120, 0, 1); A.xas(10)   # brede kolommen m=1..120, kleur = Omega
    for m in range(1, 121):
        A.vak(m - 0.42, 0.05, 0.84, 0.9, KL[OM[m]])
        if OM[m] >= 3: A.tekst(m - 1.5, 0.93, str(m), ZWART, 2)   # label alleen de zeldzame 3+ (rode) kolommen
    A.rand()
    B = Paneel(img, 0, 700, 900, 900, 0, 60, -1.3, 1.3); B.xas(10); B.lijn(0, 0, 60, 0, ZWART, 1)
    for q in [q for q in QS if q < 60]:
        j = jacobi(33, q); B.vak(q - 0.4, 0, 0.8, j if j else 0.001, GROEN if j == 1 else GRIJS)
        if q in deelt_echt: B.stip(q, 1.15, 3.0, ROOD)
        B.tekst(q - 1.5, -0.55 if j == 1 else -1.1, str(q), ZWART, 2)
    B.rand(); return A
img = C.Img(900, 900); teken_uit(img); img.save(C.OUT + '3226_twaalfkwadraat_uit.png')
img = C.Img(900, 900); teken_in(img); img.save(C.OUT + '3226_twaalfkwadraat_in.png')
print('tijd', round(time.time() - t0, 1), 's')
