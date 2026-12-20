"""32-27 Semipriem-Cunninghamketens: voor oneven K de keten T_i = 2^i*K - 1 (i = 0,1,2,...), ketenlengte =
hoeveel begintermen Omega <= 2 hebben (priem of semipriem). Kleur = patroon (louter priem / met semipriemen).
Als 15015 | K is elke term vrij van priemfactoren <= 13 (T_i = -1 mod 2,3,5,7,11,13), wat de kans per stap ongeveer
verdubbelt: pieken bij K = 15015, 45045, 75075. Puzzel 641 (praime), Cunningham. Zuivere Python."""
import math, time, sys, os, random
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
from r31_paneel import Paneel
t0 = time.time()
KMAX = 100000; IMAX = 30
def zeef(M):
    s = bytearray([1]) * (M + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(M) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, M + 1, i)))
    return s
SMALL = [p for p in range(2, 2001) if zeef(2000)[p]]          # kleine priemen voor trial division
def is_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):     # determin. voor n < 3.3*10^14
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def pollard(n):
    if n % 2 == 0: return 2
    while True:
        x = random.randrange(2, n); y = x; c = random.randrange(1, n); d = 1
        while d == 1:
            x = (x * x + c) % n; y = (y * y + c) % n; y = (y * y + c) % n; d = math.gcd(abs(x - y), n)
        if d != n: return d
def omega2(v):                                                # Omega(v) afgekapt op 3 (snel via MR + rho)
    if v < 2: return 0
    k = 0
    for p in SMALL:
        if p * p > v: break
        while v % p == 0:
            v //= p; k += 1
            if k >= 3: return 3
    if v == 1: return k
    if is_prime(v): return min(k + 1, 3)
    if k >= 1: return 3                                        # v samengesteld (>=2 factoren) plus k kleine
    d = pollard(v)                                            # k == 0: semipriem iff v = p*q, beide priem
    return 2 if is_prime(d) and is_prime(v // d) else 3
def ketenlengte(K):                                           # termen T_i = 2^i*K - 1 vanaf i=1 (allemaal oneven)
    L = 0; alle_priem = True
    for i in range(1, IMAX + 1):
        o = omega2((K << i) - 1)
        if o > 2: break
        if o == 2: alle_priem = False
        L += 1
    return L, alle_priem
LEN = {}; PUUR = {}
for K in range(3, KMAX + 1, 2):
    L, ap = ketenlengte(K); LEN[K] = L; PUUR[K] = ap
print(f'ketens berekend voor {len(LEN)} oneven K <= {KMAX}  ({time.time()-t0:.1f} s)')
import statistics as st
alle = list(LEN.values()); kamp = max(LEN, key=lambda k: LEN[k])
print(f'gem. ketenlengte {st.mean(alle):.3f}, max {LEN[kamp]} bij K = {kamp} (puur priem: {PUUR[kamp]})')
mult = [k for k in LEN if k % 15015 == 0]
print(f'15015 | K ({len(mult)} stuks: {mult}): gem. lengte {st.mean(LEN[k] for k in mult):.3f} vs overig {st.mean(LEN[k] for k in LEN if k%15015):.3f}')
top = sorted(LEN, key=lambda k: LEN[k], reverse=True)[:8]
print('langste ketens:', [(k, LEN[k], '15015|K' if k % 15015 == 0 else '') for k in top])
def rijk(K): return sum(K % q == 0 for q in (3, 5, 7, 11, 13))  # hoeveel van 3,5,7,11,13 delen K
GEM = []
for s in range(6):
    ks = [k for k in LEN if rijk(k) == s]; GEM.append(st.mean(LEN[k] for k in ks) if ks else 0.0)
    print(f'  rijkdom {s} (zoveel van 3,5,7,11,13 delen K): {len(ks)} K, gem. lengte {GEM[-1]:.2f}')
BLAUW = C.KLEUR[13]; GROEN = (40, 150, 60); ROOD = (200, 40, 40); ORANJE = C.KLEUR[5]; GRIJS = (190, 190, 195)
PAL = {0: (205, 205, 210), 1: (150, 180, 220), 2: (70, 150, 205), 3: (40, 160, 90), 4: (235, 150, 40), 5: (200, 40, 40)}
def teken_uit(img):
    A = Paneel(img, 0, 0, 900, 900, 0, KMAX, -0.5, max(alle) + 1.0); A.xas(20000); A.yas(2)
    for s in range(6):                                        # arme K onder, rijke K bovenop
        for K in range(3, KMAX + 1, 2):
            if LEN[K] == 0 or rijk(K) != s: continue
            A.stip(K, LEN[K], 0.8 + (s >= 3) * 0.9, PAL[s])
    for k in mult:                                            # 15015 | K: de rijkste klasse (alle vijf)
        A.stip(k, LEN[k], 3.5, ROOD); A.tekst(k - 2000, LEN[k] + 0.3, str(k), ROOD, 2)
    A.stip(kamp, LEN[kamp], 3.5, (0, 0, 0)); A.tekst(kamp + 1000, LEN[kamp] + 0.1, str(kamp), C.ZWART, 2)
    A.tekst(2000, max(alle) + 0.4, str(KMAX), C.ZWART, 2); A.rand()
    # inzet: gem. ketenlengte tegen primoriaal-rijkdom (0..5) -> monotoon stijgend
    R = Paneel(img, 560, 560, 885, 885, -0.4, 5.4, 0, max(GEM) * 1.25)
    R.img.rect(560, 560, 885, 885, (250, 250, 248)); R.yas(1, label=True)
    for s in range(6):
        R.vak(s - 0.38, 0, 0.76, GEM[s], PAL[s]); R.tekst(s - 0.15, max(GEM) * 1.15, str(s), C.ZWART, 2)
    R.rand()
    A.kader(max(0, kamp - 1500), kamp + 1500, -0.5, LEN[kamp] + 0.8); return A
def teken_in(img):
    # de kampioenketen: termen T_i = 2^i*K-1 als ladder, kleur = Omega (blauw priem / groen semipriem)
    K = kamp; A = Paneel(img, 0, 0, 900, 900, -0.5, 3.0, -1, LEN[K] + 1); A.yas(1, label=True)
    A.tekst(0.0, LEN[K] + 0.55, str(K), ROOD, 2)
    for i in range(1, LEN[K] + 3):
        v = (K << i) - 1; o = omega2(v); y = i - 1
        c = BLAUW if o == 1 else (GROEN if o == 2 else GRIJS)
        A.vak(0.0, y - 0.32, 2.4, 0.64, c); A.tekst(0.05, y - 0.12, str(v)[:12], C.WIT, 2)
        A.tekst(2.5, y - 0.12, str(o), c, 3)
    A.lijn(-0.5, LEN[K] - 0.5, 3.0, LEN[K] - 0.5, ROOD, 2)    # grens: hierboven breekt de keten (Omega >= 3)
    A.rand(); return A
img = C.Img(900, 900); teken_uit(img); img.save(C.OUT + '3227_cunningham_uit.png')
img = C.Img(900, 900); teken_in(img); img.save(C.OUT + '3227_cunningham_in.png')
print('tijd', round(time.time() - t0, 1), 's')
