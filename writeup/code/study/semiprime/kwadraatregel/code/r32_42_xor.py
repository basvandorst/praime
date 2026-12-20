"""32-42 XOR-vermenigvuldigen (carry-vrij = polynomen over GF(2)). Boven: raster n (x) × w (y, 2..12): groen = n deelbaar
door 2^w-1 EN de strip van w enen deelt n zonder carry (als GF(2)-polynoom 1+x+...+x^(w-1)); blauw = alleen gewone deling;
oranje = alleen carry-vrije deling. Binnen een w-rij staat n op hoogte popcount(n), zodat de punten uit elkaar liggen.
Onder: samenhangsfactor P(beide)/(P(A)P(B)) voor n < 2^16 per w (log), met de praime-waarden als streepjes.
Meting 2: ontbinding van de strip van p enen in GF(2)[x] voor p <= 31 door proefdeling (127 = 11 (x) 13, 2^31-1 = 37 (x) 41 (x) 47 (x) 55 (x) 59 (x) 61).
Theorie: Gauss (x^p - 1 over GF(2): factoren van graad d = orde van 2 mod p), Newman 1969 (w = 2), eigen (praime MERSENNE §16) voor de samenhang."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
T0 = time.time()
def pmod(a, b):
    lb = b.bit_length()
    while a and a.bit_length() >= lb: a ^= b << (a.bit_length() - lb)
    return a
def pmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
# --- meting 2: ontbinding van strips
def ontbind(F):
    out = []; d = 2
    while F.bit_length() - 1 >= 2 * d:
        for f in range(1 << d | 1, 1 << (d + 1), 2):
            while pmod(F, f) == 0 and F != f:
                out.append(f); q = 0; a = F
                # deling F / f
                while a.bit_length() >= f.bit_length():
                    s = a.bit_length() - f.bit_length(); q |= 1 << s; a ^= f << s
                F = q
        d += 1
    out.append(F); return sorted(out)
def ordp(p):
    k, v = 1, 2 % p
    while v != 1: v = v * 2 % p; k += 1
    return k
print('strip van p enen ontbonden in GF(2)[x] (factoren als getallen):')
for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
    f = ontbind((1 << p) - 1); d = ordp(p)
    print(f'  p={p:2d}: {" x ".join(map(str, f))}   ({len(f)} factoren van {p-1 if len(f)==1 else d}+1 bits; (p-1)/ord_p(2) = {(p-1)//d})')
# --- raster
L = 16; NMAX = 1 << L
pop = [0] * NMAX
for n in range(1, NMAX): pop[n] = pop[n >> 1] + (n & 1)
WS = list(range(2, 13)); cat = {}
fac = {}
for w in WS:
    m = (1 << w) - 1; A = B = AB = 0; lst = []
    for n in range(1, NMAX):
        a = (n % m == 0); b = (pmod(n, m) == 0)
        if a or b:
            lst.append((n, 2 if a and b else (1 if a else 0)))
            A += a; B += b; AB += a and b
    cat[w] = lst; fac[w] = AB * (NMAX - 1) / (A * B) if A * B else float('nan')
praime = {2: 1.20, 3: 1.73, 4: 3.31, 5: 6.17, 6: 12.5, 7: 36.9, 8: 128}
print('samenhangsfactor P(beide)/(P(A)P(B)) voor n < 2^16:')
for w in WS: print(f'  w={w:2d}: {fac[w]:7.2f}   praime: {praime.get(w, "-")}')
KL = {2: (44, 160, 44), 1: (31, 119, 180), 0: (255, 127, 14)}
def teken(img, box, r, uit):
    (xa, xb, wa, wb) = box
    A = Paneel(img, 0, 0, 900, 640 if uit else 900, xa, xb, wa - 0.5, wb + 0.5)
    ngroen = {w: sum(1 for n, k in cat[w] if k == 2 and xa <= n <= xb) for w in WS}
    for w in WS:
        if not (wa <= w <= wb): continue
        A.lijn(xa, w - 0.5, xb, w - 0.5, C.RASTER); A.tekst(xa + (xb - xa) * 0.005, w + 0.45, 'w ' + str(w), C.ZWART, 2)
        for n, k in cat[w]:
            if n < xa or n > xb: continue
            y = w - 0.42 + 0.84 * (pop[n] - 1) / max(1, n.bit_length() - 1)
            A.stip(n, y, r if k == 2 else r * 0.6, KL[k])
            if not uit and k == 2 and ngroen[w] <= 36: A.tekst(n + (xb - xa) * 0.003, y + 0.06, str(n), C.ZWART, 2)
    A.rand()
    if uit:
        B = Paneel(img, 60, 660, 900, 900, 1.5, 12.5, -0.3, 3.5)
        B.yas(1, label=False)
        for e in (0, 1, 2, 3): B.tekst(1.55, e + 0.12, str(10 ** e), C.ZWART, 2)
        for w in WS:
            v = math.log10(fac[w]); B.vak(w - 0.3, 0, 0.6, v, (120, 120, 120)); B.tekst(w - 0.1, -0.05, str(w), C.ZWART, 2)
            if w in praime: B.lijn(w - 0.45, math.log10(praime[w]), w + 0.45, math.log10(praime[w]), (200, 40, 40), 3)
        B.rand()
    return A
box_uit = (0, 8200, 2, 12); box_in = (0, 520, 2, 6)
img = C.Img(900, 900); A = teken(img, box_uit, 1.0, True); A.kader(*box_in); img.save(C.OUT + '3242_xor_uit.png')
img = C.Img(900, 900); teken(img, box_in, 3.0, False); img.save(C.OUT + '3242_xor_in.png')
print('klaar', round(time.time() - T0, 1), 's')
