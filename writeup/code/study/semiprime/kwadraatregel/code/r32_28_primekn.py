"""32-28 Prime(kn) - k*Prime(n): raster k (delers van 30030) x n; cel donker als Prime(kn) - k*Prime(n) priem is.
Voor elke priem p | k geldt Prime(kn) - k*Prime(n) == Prime(kn) (mod p) != 0, dus een primoriale k (2,6,30,210,2310)
wist de kleine factoren uit en de priemkans springt omhoog -> horizontale dichtheidssprongen. Puzzel P30 (praime,
IDEAS 176). Zuivere Python."""
import math, time, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
NMAX = 60                                                     # n = 1..60
# delers van 30030 = 2*3*5*7*11*13
divs = [1]
for p in (2, 3, 5, 7, 11, 13): divs = divs + [d * p for d in divs]
DIV = sorted(divs)                                           # 64 delers
KMAX = DIV[-1]                                               # 30030
LIM = 31_000_000                                             # zeef: genoeg voor de (kn)-de priem (kn <= 30030*60 = 1.8*10^6)
def zeef(M):
    s = bytearray([1]) * (M + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(M) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, M + 1, i)))
    return s
Z = zeef(LIM)
P = [i for i in range(2, LIM + 1) if Z[i]]                   # priemenlijst; P[j-1] = j-de priem
print(f'zeef tot {LIM}: {len(P)} priemen, grootste nodig: index {KMAX * NMAX}  ({time.time()-t0:.1f} s)')
assert len(P) >= KMAX * NMAX, 'te weinig priemen; verhoog LIM'
def is_prime(n):
    if n < 2: return False
    if n <= LIM: return bool(Z[n])
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def waarde(k, n): return P[k * n - 1] - k * P[n - 1]         # Prime(kn) - k*Prime(n)
CEL = {}                                                     # (ki, n) -> priem?
for ki, k in enumerate(DIV):
    for n in range(1, NMAX + 1):
        CEL[(ki, k, n)] = is_prime(waarde(k, n))
# dichtheid per k-kolom + primoriale boost = waargenomen dichtheid / naieve 1/ln(waarde)-basislijn
dich = []; boost = []; theo = []
for k in DIV:
    c = 0; base = 0.0
    for n in range(1, NMAX + 1):
        v = waarde(k, n); c += is_prime(v)
        if v > 2: base += 1 / math.log(v)
    d = c / NMAX; dich.append(d); b = base / NMAX
    boost.append(d / b if b > 0 else 0.0)
    t = 1.0
    for q in (2, 3, 5, 7, 11, 13):
        if k % q == 0: t *= q / (q - 1)
    theo.append(t)                                           # Hardy-Littlewood-boost ∏_{q|k} q/(q-1)
print('k (deler van 30030): dichtheid, boost (waarg./naief), theorie ∏ q/(q-1):')
for k, d, b, t in zip(DIV, dich, boost, theo):
    if k in (1, 2, 6, 30, 210, 2310, 30030): print(f'  k = {k:>5}: dicht {d:.3f}, boost {b:.2f}, theorie {t:.2f}')
best = (0, 0, 0)                                             # langste rij opeenvolgende n met priem
for k in DIV:
    run = 0
    for n in range(1, NMAX + 1):
        run = run + 1 if is_prime(waarde(k, n)) else 0
        if run > best[0]: best = (run, k, n - run + 1)
print(f'langste rij opeenvolgende n met priem: {best[0]} (k = {best[1]}, n = {best[2]}..{best[2]+best[0]-1})')
BLAUW = C.KLEUR[13]; ROOD = (200, 40, 40); LICHT = (238, 238, 234); DONKER = (30, 60, 110)
def teken_uit(img):
    nk = len(DIV)
    A = Paneel(img, 0, 0, 760, 760, -0.5, nk - 0.5, 0.5, NMAX + 0.5)  # x = kolomindex, y = n
    for ki, k in enumerate(DIV):
        for n in range(1, NMAX + 1):
            A.vak(ki - 0.5, n - 0.5, 1, 1, DONKER if CEL[(ki, k, n)] else LICHT)
    for ki, k in enumerate(DIV):                              # markeer de primoriale kolommen
        if k in (2, 6, 30, 210, 2310, 30030): A.lijn(ki, 0.5, ki, NMAX + 0.5, ROOD, 1); A.tekst(ki - 1.5, NMAX + 1.2, str(k), ROOD, 2)
    A.rand()
    # rechts: dichtheid per kolom (liggend), rode stippen op de primoriale k
    R = Paneel(img, 760, 0, 900, 760, 0, max(dich) * 1.2, 0.5, NMAX + 0.5)
    for ki, k in enumerate(DIV):
        yy = (ki + 0.5) / len(DIV) * NMAX + 0.5
        R.vak(0, yy - NMAX / len(DIV) / 2, dich[ki], NMAX / len(DIV) * 0.9, ROOD if k in (2, 6, 30, 210, 2310, 30030) else BLAUW)
    R.rand()
    # onder: boost (waarg./naief, blauw) en theorie ∏q/(q-1) (rode stip) tegen aantal priemdelers van k
    import statistics as st
    nb = {}; nt = {}
    for k, b, t in zip(DIV, boost, theo):
        w = sum(k % q == 0 for q in (2,3,5,7,11,13))
        if k > 1: nb.setdefault(w, []).append(b); nt.setdefault(w, []).append(t)
    B = Paneel(img, 0, 760, 900, 900, -0.4, 6.4, 0, 6.5); B.yas(1, label=True)
    for w in range(7):
        if w in nb:
            B.vak(w - 0.35, 0, 0.7, st.mean(nb[w]), DONKER); B.stip(w, st.mean(nt[w]), 4, ROOD)
            B.tekst(w - 0.1, 6.2, str(w), C.ZWART, 2)
    B.rand(); return A
def teken_in(img):                                           # inzoom: kolommen k=1,2,6,30,210,2310 naast elkaar
    sel = [1, 2, 6, 30, 210, 2310]
    A = Paneel(img, 0, 0, 900, 900, -0.5, len(sel) - 0.5, 0.5, NMAX + 0.5); A.yas(5, label=True)
    for j, k in enumerate(sel):
        ki = DIV.index(k)
        for n in range(1, NMAX + 1): A.vak(j - 0.5, n - 0.5, 1, 1, DONKER if CEL[(ki, k, n)] else LICHT)
        A.tekst(j - 0.4, NMAX + 1.0, str(k), ROOD, 3)
    for j in range(len(sel) + 1): A.lijn(j - 0.5, 0.5, j - 0.5, NMAX + 0.5, C.RASTER, 1)
    A.rand(); return A
img = C.Img(900, 900); teken_uit(img); img.save(C.OUT + '3228_primekn_uit.png')
img = C.Img(900, 900); teken_in(img); img.save(C.OUT + '3228_primekn_in.png')
print('tijd', round(time.time() - t0, 1), 's')
