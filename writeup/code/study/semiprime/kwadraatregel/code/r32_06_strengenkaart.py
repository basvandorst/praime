"""32-06 strengenkaart: lopende streng van opeenvolgende priemen in één restklasse mod 6 (en mod 3, mod 4).
uit: per maximale streng één stip (log10 laatste priem, lengte), kleur = klasse (blauw ≡1 mod6, rood ≡5 mod6);
recordstrengen als vlaggen met lengte-label. in: eerste start van een streng van EXACT n stuks ≡ 1 mod 6
(7, 31, 151, 3049, 7351, 1741, 19471, …) als niet-monotone trap (1741 bij n=6 ligt vóór 7351 bij n=5).
Theorie: Shiu 2000 (willekeurig lange strengen priemen in één klasse mod q); repo FACTS 4012/4024, tellingen eigen.
Meting: records per klasse tot 10^7 en de niet-monotonie van de reeks. Zuivere Python."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
from r14_common import priemen
t0 = time.time()
N = 10**7
P = [p for p in priemen(N) if p > 3]

def strengen(mod, cls_int):
    """Alle maximale strengen (lengte, laatste priem, klasse); first_exact[n]=eerste start van streng van exact n in klasse cls_int; records."""
    runs = []; first_exact = {}; recs = []; best = 0
    cur = P[0] % mod; L = 1; start = P[0]; last = P[0]
    for p in P[1:] + [None]:
        r = (p % mod) if p is not None else -1
        if r == cur:
            L += 1; last = p
        else:
            runs.append((L, last, cur))
            if cur == cls_int and L not in first_exact: first_exact[L] = start
            if L > best: best = L; recs.append((L, last, cur, start))
            if p is None: break
            cur = r; L = 1; start = p; last = p
    return runs, first_exact, recs

runs6, fe6, recs6 = strengen(6, 1)
_, fe3, _ = strengen(3, 1)
_, fe4, _ = strengen(4, 3)
maxlen = max(L for L, *_ in runs6)
print(f'priemen 5..{N}: {len(P)}; langste streng mod6 = {maxlen}')
print('mod6 ≡1 eerste start van exact n:', {n: fe6[n] for n in sorted(fe6) if n <= 13})
print('records mod6 (lengte, laatste p, klasse, start):', recs6)
print(f'niet-monotoon: n=5 start {fe6[5]}, n=6 start {fe6[6]} (1741 < 7351: {fe6[6] < fe6[5]})')
print('mod3 ≡1 eerste start exact n:', {n: fe3[n] for n in sorted(fe3) if n <= 13})
print('mod4 ≡3 eerste start exact n:', {n: fe4[n] for n in sorted(fe4) if n <= 15})

BLAUW = C.KLEUR[13]; ROOD = C.KLEUR[3]
KL = {1: BLAUW, 5: ROOD}

def uit():
    img = C.Img(900, 900)
    A = Paneel(img, 70, 20, 890, 860, 0.6, 7.05, 0, maxlen + 1.5)
    A.xas(1); A.yas(1)
    # per maximale streng één stip
    for L, last, cls in runs6:
        A.stip(math.log10(last), L, 0.5 if L < 4 else 1.4, KL.get(cls, C.GRIJS))
    # recordtrap (langste streng tot nu toe) als zwarte trap + vlaggen
    xs = [math.log10(last) for L, last, cls, st in recs6]; ys = [L for L, *_ in recs6]
    A.trap(xs, ys, C.ZWART, 2)
    for L, last, cls, st in recs6:
        x = math.log10(last)
        A.lijn(x, 0, x, L, (170, 170, 170), 1)
        A.tekst(x - 0.04, L + 0.35, str(L), KL.get(cls, C.GRIJS), 2)
    return img, A

def inn():
    img = C.Img(900, 900)
    B = Paneel(img, 70, 40, 890, 870, 0.5, 13.5, 0.4, 7.0)
    B.xas(1); B.yas(1)
    ns = [n for n in sorted(fe6) if n <= 13]
    xs = ns; ys = [math.log10(fe6[n]) for n in ns]
    B.trap(xs, ys, (170, 170, 170), 1)
    for n in ns:
        y = math.log10(fe6[n])
        B.stip(n, y, 6, BLAUW)
        B.tekst(n - 0.35, y + 0.22, str(fe6[n]), C.ZWART, 2)
    # markeer de dip n=6
    B.lijn(6, 0.4, 6, math.log10(fe6[6]), (200, 40, 40), 1)
    return img, B

img, A = uit()
# rood kader om het ingezoomde gebied (p <= 10^4.2, lengte <= 7.5)
A.kader(math.log10(5), 4.3, 0.5, 7.5)
img.save(C.OUT + '3206_strengenkaart_uit.png')
img, B = inn(); img.save(C.OUT + '3206_strengenkaart_in.png')
print('tijd', round(time.time() - t0, 1), 's')
